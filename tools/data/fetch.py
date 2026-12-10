"""Manifest-driven downloader for the OPEN datasets of this project (tools/data/data_manifest.json).

    python tools/data/fetch.py list [--batch N]        sizes and state of each item; reads only file lists / metadata (HEAD or small text files), no data
    python tools/data/fetch.py get --batch N --yes     downloads a batch; refuses without --yes (the user approves batch by batch)
    python tools/data/fetch.py get --id ITEM --yes [--include REGEX]   one item, optionally a subset of its files

Rules: files go to data-raw/<dataset>/ and are never extracted or executed; resumable (HTTP Range); size and md5 verified when the source gives them; the sha256 of every
file is appended to data-raw/SHA256SUMS.txt; no login wall, captcha or challenge is bypassed (a 401/403 stops the item with the reason).
Run it with the project's Python (.venv); it uses only the standard library.
"""
import argparse, hashlib, json, os, re, sys, threading, time, urllib.error, urllib.parse, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
UA = "spark-and-icu-research-fetch/1.0"
CHUNK = 1 << 20


def http(url, method="GET", headers=None):
    req = urllib.request.Request(url, method=method, headers={"User-Agent": UA, **(headers or {})})
    return urllib.request.urlopen(req, timeout=60)


def head_size(url):
    try:
        with http(url, "HEAD") as r:
            return int(r.headers.get("Content-Length", -1))
    except Exception:
        return -1


def physionet_files(item):
    """(relative path, size or None, sha256) of every file of a PhysioNet project, from its SHA256SUMS.txt (a small text file)."""
    base = f"https://physionet.org/files/{item['slug']}/{item['version']}/"
    with http(base + "SHA256SUMS.txt") as r:
        text = r.read().decode("utf-8", "replace")
    rx = re.compile(item.get("include", ".*"))
    out = []
    for line in text.splitlines():
        m = re.match(r"^([0-9a-f]{64})\s+\*?(.+)$", line.strip())
        if m and rx.search(m.group(2)):
            out.append((m.group(2), None, m.group(1), base + urllib.parse.quote(m.group(2))))
    return out


def expand(item, include=None):
    """List of dicts(dest, url, bytes, md5, sha256) for an item."""
    k = item["kind"]
    files = []
    if k == "physionet":
        for rel, size, sha, url in physionet_files(item):
            if include and not re.search(include, rel):
                continue
            files.append(dict(dest=rel, url=url, bytes=size, md5=None, sha256=sha))
    elif k == "dataverse":
        for f in item["files"]:
            if include and not re.search(include, f["name"]):
                continue
            q = f"?format={f['format']}" if f.get("format") else ""
            files.append(dict(dest=f["dest"], url=f"{item['base']}/api/access/datafile/{f['id']}{q}", bytes=f.get("bytes") if not f.get("format") else None, md5=f.get("md5"), sha256=None))
    elif k == "vitaldb_tracks":  # one track per case through the public API: tid from trks.csv, the cases from a column of another table
        import csv
        ids = [row[item["case_column"]] for row in csv.DictReader(open(ROOT / item["cases_from"], encoding="utf-8-sig"))]
        want = {str(int(float(i))) for i in ids}
        for row in csv.DictReader(open(ROOT / "data-raw" / "vitaldb" / "trks.csv", encoding="utf-8-sig")):
            if row["tname"] == item["track"] and row["caseid"] in want:
                files.append(dict(dest=f"{item['subdir']}/{int(row['caseid']):04d}.gz", url=f"https://api.vitaldb.net/{row['tid']}", bytes=None, md5=None, sha256=None))
    elif k == "http":
        for u in item["urls"]:
            files.append(dict(dest=Path(urllib.parse.urlparse(u).path).name + ".csv", url=u, bytes=None, md5=None, sha256=None))
    if item.get("sample"):  # a seeded random sample of the files (size and seed are in the manifest), in a fixed order
        import random
        keep = sorted(files, key=lambda f: f["dest"])
        pool = [f for f in keep if re.search(item["sample"].get("pattern", r"[.]vital$"), f["dest"])]   # only the data files are sampled; the metadata files are always kept
        files = [f for f in keep if f not in pool] + random.Random(item["sample"]["seed"]).sample(pool, min(item["sample"]["n"], len(pool)))
    return files


def target(item, f):
    return ROOT / "data-raw" / item["dataset"] / f["dest"]


def download(url, dest, expect_bytes=None):
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    have = part.stat().st_size if part.exists() else 0
    headers = {"Range": f"bytes={have}-"} if have else {}
    try:
        r = http(url, headers=headers)
    except urllib.error.HTTPError as e:
        if e.code == 416 and part.exists():  # already complete
            part.replace(dest)
            return
        raise
    mode = "ab" if have and r.status == 206 else "wb"
    with r, open(part, mode) as out:
        while True:
            chunk = r.read(CHUNK)
            if not chunk:
                break
            out.write(chunk)
    part.replace(dest)


def download_parallel(url, dest, size, n):
    """Large file on a server that throttles each connection: the missing tail of `<dest>.part` is split into `n` byte ranges fetched at the same time (each resumable in its own
    `.part.<i>` file), then joined in order. Same bytes as a single download; the md5/sha256 check afterwards is unchanged."""
    from concurrent.futures import ThreadPoolExecutor
    part = dest.with_suffix(dest.suffix + ".part")
    have = part.stat().st_size if part.exists() else 0
    if have >= size:
        part.replace(dest)
        return
    edges = [have + (size - have) * i // n for i in range(n + 1)]

    def one(i):
        a, b = edges[i], edges[i + 1] - 1
        sub = dest.with_suffix(dest.suffix + f".part.{i}")
        for attempt in range(40):
            got = sub.stat().st_size if sub.exists() else 0
            if a + got > b:
                return
            try:
                with http(url, headers={"Range": f"bytes={a + got}-{b}"}) as r, open(sub, "ab") as out:
                    while True:
                        chunk = r.read(CHUNK)
                        if not chunk:
                            break
                        out.write(chunk)
            except (urllib.error.URLError, TimeoutError, ConnectionError):
                pass
            time.sleep(min(30, 2 * (attempt + 1)))
        raise RuntimeError(f"range {i} did not complete")

    with ThreadPoolExecutor(n) as ex:
        list(ex.map(one, range(n)))
    with open(part, "ab") as out:
        for i in range(n):
            sub = dest.with_suffix(dest.suffix + f".part.{i}")
            with open(sub, "rb") as fh:
                while True:
                    chunk = fh.read(CHUNK)
                    if not chunk:
                        break
                    out.write(chunk)
    for i in range(n):
        dest.with_suffix(dest.suffix + f".part.{i}").unlink()
    if part.stat().st_size != size:
        raise RuntimeError(f"joined size {part.stat().st_size} != {size}")
    part.replace(dest)


def digest(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(CHUNK), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["list", "get"])
    ap.add_argument("--batch", type=int)
    ap.add_argument("--id")
    ap.add_argument("--include")
    ap.add_argument("--connections", type=int, default=1, help="parallel byte ranges for files over 100 MB with a known size (servers that throttle each connection)")
    ap.add_argument("--workers", type=int, default=1, help="files downloaded at the same time (each file itself is one connection unless --connections is set)")
    ap.add_argument("--yes", action="store_true", help="the user has approved this download")
    a = ap.parse_args()
    items = json.load(open(ROOT / "tools" / "data" / "data_manifest.json", encoding="utf-8"))["items"]
    sel = [i for i in items if (a.batch is None or i["batch"] == a.batch) and (a.id is None or i["id"] == a.id)]
    if not sel:
        sys.exit("nothing selected")
    if a.cmd == "get" and not a.yes:
        sys.exit("Refusing to download without --yes: run `list` first and have the batch approved.")
    sums = ROOT / "data-raw" / "SHA256SUMS.txt"
    for item in sel:
        try:
            files = expand(item, a.include)
        except Exception as e:  # a source that is down or asks for a login stops this item only
            print(f"[{item['id']}] cannot list: {e}")
            continue
        known = sum(f["bytes"] or 0 for f in files)
        print(f"[batch {item['batch']}] {item['id']} -> data-raw/{item['dataset']}/  {len(files)} file(s)  licence: {item['license']}  listed size: {known / 1e6:,.1f} MB"
              + (f"  (item total about {item['approx_bytes'] / 1e9:,.1f} GB)" if item.get("approx_bytes") else ""))
        if a.cmd == "list":
            for f in files[:6]:
                print(f"    {f['dest']}  {f['bytes'] if f['bytes'] is not None else '?'}  {'present' if target(item, f).exists() else 'absent'}")
            if len(files) > 6:
                print(f"    ... {len(files) - 6} more")
            continue
        lock = threading.Lock()
        stats = {"done": 0, "stopped": False}

        def one_file(f):
            """Download and verify one file; returns a short status string. A 4xx stops the whole item (login wall, guestbook, challenge: never bypassed)."""
            if stats["stopped"]:
                return "skipped"
            dest = target(item, f)
            if dest.exists():
                return "present"
            try:
                for attempt in range(6):  # transient server errors (5xx, timeouts) are retried with a growing pause
                    try:
                        if a.connections > 1 and f["bytes"] and f["bytes"] > 100_000_000:
                            download_parallel(f["url"], dest, f["bytes"], a.connections)
                        else:
                            download(f["url"], dest, f["bytes"])
                        break
                    except urllib.error.HTTPError as e:
                        if e.code < 500 or attempt == 5:
                            raise
                    except (urllib.error.URLError, TimeoutError, ConnectionError):
                        if attempt == 5:
                            raise
                    time.sleep(5 * (attempt + 1))
            except urllib.error.HTTPError as e:
                if e.code < 500:
                    stats["stopped"] = True
                return f"STOP {f['dest']}: HTTP {e.code} {e.reason} (not bypassed; a login, guestbook or challenge may be required)"
            except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
                return f"FAILED {f['dest']}: {e}"
            if item["kind"] == "http":  # the API serves gzip-encoded tables: store them as plain CSV
                with open(dest, "rb") as fh:
                    gz = fh.read(2) == b"\x1f\x8b"
                if gz:
                    import gzip, shutil
                    tmp = dest.with_suffix(dest.suffix + ".gunzip")
                    with gzip.open(dest, "rb") as src, open(tmp, "wb") as out:
                        shutil.copyfileobj(src, out)
                    tmp.replace(dest)
            if (f["md5"] and digest(dest, "md5") != f["md5"]) or (f["sha256"] and digest(dest, "sha256") != f["sha256"]):
                dest.rename(dest.with_suffix(dest.suffix + ".bad"))
                return f"CHECKSUM MISMATCH {f['dest']}: file kept as {dest.name}.bad"
            with lock:
                with open(sums, "a", encoding="utf-8") as fh:
                    fh.write(f"{digest(dest, 'sha256')}  data-raw/{item['dataset']}/{f['dest']}  {time.strftime('%Y-%m-%d')}  {item['id']}" + chr(10))
                stats["done"] += 1
                if stats["done"] % 25 == 0 or len(files) < 25:
                    print(f"    {stats['done']} new file(s); last {f['dest']}", flush=True)
            return "ok"

        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max(1, a.workers)) as ex:
            results = list(ex.map(one_file, files))
        problems = [r for r in results if r not in ("ok", "present", "skipped")]
        print(f"    {results.count('ok')} downloaded, {results.count('present')} already present, {len(problems)} problem(s)")
        for r in problems[:10]:
            print("    " + r)
    print("done")


if __name__ == "__main__":
    main()
