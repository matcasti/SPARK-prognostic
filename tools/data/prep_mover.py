"""MOVER (UC Irvine, EPIC 2017-2022) intraoperative ECG -> NN-interval recordings of the perioperative window and one QC line per surgery (as prep_vitaldb.py).

    python -I tools/data/prep_mover.py md5 data-raw/mover/epic_wave_1_v2.tar.gz          the archive's md5 against data-raw/mover/md5sum_<archive>.txt (exit 1 if they differ)
    python -I tools/data/prep_mover.py extract data-raw/mover/epic_wave_1_v2.tar.gz      one pass over a waveform archive: ECG chunks inside the windows -> data/mover/work/<LOG_ID>/
    python -I tools/data/prep_mover.py detect [--workers 3] [--redo]                     R peaks, NN screen and AF screen per surgery -> data/mover/<LOG_ID>.csv and qc/<LOG_ID>.json
    python -I tools/data/prep_mover.py merge                                             qc/*.json -> data/mover/prep_qc.csv and a summary
    python -I tools/data/prep_mover.py selftest                                          decoding and the chunk screen on synthetic chunks (no data)

Format: one XML per 30 min, `<PAT_ID>IP-<UTC time>.xml`, one `cpc` element per 1.5 s holding GE_ECG (and GE_ART) chunks of 180 little-endian int16 samples in base64.
The `Hz` field says 180 but the time stamps give 120 Hz (the ECG rate at 120 Hz equals the arterial pulse rate), so FS = 120. File times are UTC; `tzoffset` gives local time,
which is the clock of the EMR. An archive is either one file or, as a parallel download may leave it, the pieces <archive>.parts/<start offset>.seg,
read in order as one stream (never joined on disk; contiguity is checked). Chunks whose samples alternate in sign around a flat line (a fill without physiological content) and flat chunks are treated as missing signal.
Window (as VitalDB, config.R domains$or): the 2 hours that end 10 minutes before the end of anaesthesia (AN_STOP_DATETIME), not before its start; minute resolution.
A surgery is linked to the files of its patient through EPIC_MRN_PAT_ID.csv (LOG_ID -> PAT_ID). No outcome is read here.
"""
import argparse, base64, io, json, re, sys, tarfile, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
RAW = ROOT / "data-raw" / "mover"
OUT = ROOT / "data" / "mover"
WORK = OUT / "work"
FS, CHUNK_S = 120.0, 1.5
WIN_MIN, LAST_MIN, MIN_USABLE_MIN = 120.0, 10.0, 30.0
NAME = re.compile(r"/([0-9a-f]{16})IP-(\d{4}-\d{2}-\d{2}-\d{2}-\d{2}-\d{2})")


class _Pieces(io.RawIOBase):
    """Reads (file, bytes to skip at its start) pairs one after another as one stream."""
    def __init__(self, parts):
        self.parts, self.i, self.f = parts, -1, None
        self._next()
    def _next(self):
        if self.f is not None:
            self.f.close()
        self.i += 1
        self.f = None
        if self.i < len(self.parts):
            q, skip = self.parts[self.i]
            self.f = open(q, "rb"); self.f.seek(skip)
    def readable(self):
        return True
    def readinto(self, b):
        while self.f is not None:
            n = self.f.readinto(b)
            if n:
                return n
            self._next()
        return 0


def open_archive(archive):
    """A binary stream of the archive: the file itself, or its pieces in offset order. A piece that starts inside an earlier one (two connections over the same bytes of the
    same file) is read from where the earlier one ends; a missing byte stops with an error. Returns (stream, size, marked complete)."""
    p = Path(archive)
    if p.is_file():
        return open(p, "rb"), p.stat().st_size, True
    d = Path(str(p) + ".parts")
    segs = sorted((q for q in d.glob("*.seg") if q.stat().st_size > 0), key=lambda q: int(q.stem))
    if not segs:
        raise FileNotFoundError(f"neither {p} nor pieces in {d}")
    pos, parts = 0, []
    for q in segs:
        a, n = int(q.stem), q.stat().st_size
        if a > pos:
            raise ValueError(f"{d}: bytes {pos}-{a - 1} are missing (piece {q.name})")
        if a + n > pos:
            parts.append((q, pos - a)); pos = a + n
    done = (d / "complete").is_file() and int((d / "complete").read_text().strip()) == pos
    return io.BufferedReader(_Pieces(parts), 1 << 22), pos, done


def md5(archive):
    import hashlib
    f, size, done = open_archive(archive)
    h = hashlib.md5()
    with f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    want = (Path(archive).parent / f"md5sum_{Path(archive).name}.txt").read_text().split()[0].lower()
    ok = h.hexdigest() == want
    print(f"{Path(archive).name}: {size:,} bytes, complete marker {done}, md5 {h.hexdigest()} {'OK' if ok else 'DIFFERS from ' + want}")
    sys.exit(0 if ok else 1)


def cpc_elements(data):
    """The complete `cpc` elements of one XML file, in order, and whether the file was readable to its end. An empty or truncated file (a few occur in the archives)
    keeps the elements before the point where it breaks."""
    import xml.etree.ElementTree as ET
    pp, out = ET.XMLPullParser(events=("end",)), []
    try:
        pp.feed(data); pp.close()
        ok = True
    except ET.ParseError:
        ok = False
    try:
        for _, e in pp.read_events():                  # a parse error can also be queued among the events
            if e.tag == "cpc":
                out.append(e)
    except ET.ParseError:
        ok = False
    return out, ok


def decode(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<i2")


def usable(x):
    """False for the sign-alternating fill (lag-1 differences far larger than lag-2 ones) and for flat chunks."""
    x = x.astype(float)
    if x.size < 10 or np.ptp(x) < 5:
        return False
    return not (np.median(np.abs(np.diff(x))) > 3 * max(1.0, np.median(np.abs(x[2:] - x[:-2]))))


def windows():
    """LOG_ID, PAT_ID and the analysis window (local time) of every EPIC surgery."""
    import pandas as pd
    with tarfile.open(RAW / "EPIC_EMR.tar.gz", "r:gz") as t:
        for m in t:
            if m.name.endswith("patient_information.csv"):
                d = pd.read_csv(t.extractfile(m), dtype=str, usecols=["LOG_ID", "AN_START_DATETIME", "AN_STOP_DATETIME"])
                break
    x = pd.read_csv(RAW / "EPIC_MRN_PAT_ID.csv", dtype=str, usecols=["LOG_ID", "PAT_ID"]).drop_duplicates("LOG_ID")
    d = d.drop_duplicates("LOG_ID").merge(x, on="LOG_ID")
    for c in ("AN_START_DATETIME", "AN_STOP_DATETIME"):
        d[c] = pd.to_datetime(d[c], format="%m/%d/%y %H:%M", errors="coerce")
    d = d.dropna(subset=["AN_START_DATETIME", "AN_STOP_DATETIME"])
    d["w1"] = d["AN_STOP_DATETIME"] - pd.Timedelta(minutes=LAST_MIN)
    d["w0"] = np.maximum(d["w1"] - pd.Timedelta(minutes=WIN_MIN), d["AN_START_DATETIME"])
    return d[d["w1"] > d["w0"]]


def extract(archive):
    """One sequential pass over a .tar.gz (no extraction to disk). For each patient file that can overlap a window, the usable ECG chunks inside the window are kept as
    work/<LOG_ID>/<file>.npz (local time of each chunk in seconds from the window start, samples n x 180). Re-running repeats the pass. The three EPIC archives repeat most files (same patient and time stamp in the name): a file already kept is compared
    with the new one and only counted when identical; a different version is kept beside it as <file>__<archive>.npz (step `detect` keeps each chunk once)."""
    import pandas as pd
    import xml.etree.ElementTree as ET
    w = windows()
    by_pat = {p: g[["LOG_ID", "w0", "w1"]].to_numpy() for p, g in w.groupby("PAT_ID")}
    tag = Path(archive).name.split(".")[0]
    log = OUT / f"extract_{tag}.log"
    OUT.mkdir(parents=True, exist_ok=True)
    n_files = n_used = n_chunks = n_good = n_broken = n_badchunk = n_same = n_differ = 0
    t0 = time.time()
    src, size, done = open_archive(archive)
    if not done:
        print(f"warning: {archive} is not marked complete ({size:,} bytes)", flush=True)
    early = False
    with src, tarfile.open(fileobj=src, mode="r|gz") as t:
        try:
            for m in t:
                if not m.isfile():
                    continue
                mt = NAME.search(m.name)
                if not mt:
                    continue
                n_files += 1
                if n_files % 2000 == 0:
                    msg = (f"{time.strftime('%H:%M:%S')} files {n_files}, kept {n_used}, chunks in windows {n_chunks}, usable {n_good}, unreadable files {n_broken}, already kept: identical {n_same}, different {n_differ}, "
                           f"{time.time() - t0:.0f} s")
                    print(msg, flush=True); log.open("a").write(msg + "\n")
                cand = by_pat.get(mt.group(1))
                if cand is None:
                    continue
                start_utc = pd.Timestamp(mt.group(2)[:10] + " " + mt.group(2)[11:].replace("-", ":"))
                # local time is UTC - 7 or 8 h; keep the file if [start - 8 h, start - 7 h + 35 min] can meet a window
                lo, hi = start_utc - pd.Timedelta(hours=8, minutes=5), start_utc - pd.Timedelta(hours=7) + pd.Timedelta(minutes=35)
                cand = [c for c in cand if c[1] <= hi and c[2] >= lo]
                if not cand:
                    continue
                elems, ok = cpc_elements(t.extractfile(m).read())
                n_broken += not ok
                keep = {c[0]: ([], []) for c in cand}
                for cpc in elems:
                    g = next((e for e in cpc.iter("mg") if e.get("name") == "GE_ECG"), None)
                    if g is None:
                        continue
                    try:
                        tl = pd.Timestamp(cpc.get("datetime")).tz_localize(None) + pd.Timedelta(hours=int(cpc.get("tzoffset", "-08").split(":")[0]))
                    except Exception:                                  # no readable time stamp: the chunk cannot be placed
                        n_badchunk += 1
                        continue
                    for lid, a, b in cand:
                        if a <= tl <= b:
                            n_chunks += 1
                            try:
                                x = decode(next(e.text for e in g if e.get("name") == "Wave"))
                            except Exception:                          # a chunk without a decodable wave counts as missing signal
                                n_badchunk += 1
                                continue
                            if usable(x) and x.size == 180:
                                n_good += 1
                                keep[lid][0].append((tl - a).total_seconds()); keep[lid][1].append(x)
                for lid, (ts, xs) in keep.items():
                    if ts:
                        d = WORK / lid
                        d.mkdir(parents=True, exist_ok=True)
                        tt, xx, dest = np.asarray(ts), np.vstack(xs), d / (Path(m.name).stem + ".npz")
                        if dest.exists():
                            with np.load(dest) as old:
                                same = old["t"].shape == tt.shape and old["x"].shape == xx.shape and np.array_equal(old["t"], tt) and np.array_equal(old["x"], xx)
                            if same:
                                n_same += 1; n_used += 1
                                continue
                            n_differ += 1; dest = d / (Path(m.name).stem + f"__{tag}.npz")
                        tmp = d / (Path(m.name).stem + ".tmp.npz")
                        np.savez_compressed(tmp, t=tt, x=xx)
                        tmp.replace(dest)
                        n_used += 1
        except (tarfile.ReadError, EOFError) as e:
            print(f"archive ends early ({type(e).__name__}): partial download?", flush=True)
            log.open("a").write(f"archive ends early: {e}\n")
            early = True
    msg = f"{'partial' if early else 'done'} {tag}: files {n_files}, kept {n_used}, chunks in windows {n_chunks}, usable {n_good}, unreadable files {n_broken}, undecodable chunks {n_badchunk}, already kept: identical {n_same}, different {n_differ}, {time.time() - t0:.0f} s"
    print(msg); log.open("a").write(msg + "\n")
    (OUT / f"extract_{tag}.{'partial' if early else 'done'}").write_text(msg, encoding="utf-8")


def one(lid):
    import pandas as pd, beats, af_screen
    t0 = time.time()
    qc = dict(record=lid)
    try:
        parts = [np.load(p) for p in sorted((WORK / lid).glob("*.npz"))]
        ts = np.concatenate([p["t"] for p in parts]); xs = np.concatenate([p["x"] for p in parts])
        o = np.argsort(ts); ts, xs = ts[o], xs[o]
        keep = np.r_[True, np.diff(ts) > 0.5]            # a chunk seen twice (overlapping files) is kept once
        ts, xs = ts[keep], xs[keep]
        usable_min = len(ts) * CHUNK_S / 60
        qc.update(usable_min=float(usable_min), window_min=float(WIN_MIN))
        if usable_min < MIN_USABLE_MIN:
            qc.update(status=f"fewer than {MIN_USABLE_MIN:.0f} usable minutes")
        else:
            # contiguous runs of chunks (next chunk within 2 s) are detected separately, so that no interval spans a gap
            brk = np.flatnonzero(np.diff(ts) > 2.0) + 1
            T, R, n_beats, n_nn, span, pk_all = [], [], 0, 0, 0.0, []
            for s, e in zip(np.r_[0, brk], np.r_[brk, len(ts)]):
                if (e - s) * CHUNK_S < 60:
                    continue
                sig = xs[s:e].ravel().astype(float)
                pk = beats.detect_rpeaks_fast(sig, FS) + ts[s]
                tt, rr, q = beats.rr_nn(pk)
                T.append(tt + pk[0] if len(pk) else tt); R.append(rr); pk_all.append(pk)
                n_beats += q["n_beats"]; n_nn += q["n_nn"]; span += q["duration_h"] * 3600
            if not R:
                qc.update(status="no run of 60 s")
            else:
                tt, rr = np.concatenate(T), np.concatenate(R)
                flagged = []
                thr = json.loads((ROOT / "tools" / "data" / "af_screen_model.json").read_text())["threshold"]
                for pk in pk_all:
                    for s in np.arange(pk[0], pk[-1] - 60, 30.0) if len(pk) > 60 else []:
                        mm = (pk >= s) & (pk < s + 60)
                        rrw = np.diff(pk[mm])
                        if mm.sum() >= 30 and not ((rrw > 3.0).any() or (rrw < 0.2).any()):
                            p = af_screen.score_windows([rrw])[0]
                            if np.isfinite(p):
                                flagged.append(float(p >= thr))
                OUT.mkdir(parents=True, exist_ok=True)
                pd.DataFrame({"time": tt, "rri": rr}).to_csv(OUT / f"{lid}.csv", index=False, float_format="%.4f")
                qc.update(status="ok" if len(rr) >= 60 else "too few NN intervals", n_beats=n_beats, n_nn=n_nn, n_runs=len(R),
                          valid_frac=float(min(1.0, rr.sum() / span)) if span > 0 else 0.0, frac_ectopic=float(1 - n_nn / max(1, n_beats - len(R))),
                          af_share=float(np.mean(flagged)) if flagged else None, af_windows=len(flagged), duration_h=float(span / 3600))
    except Exception as e:
        qc.update(status=f"error: {type(e).__name__}: {e}"[:200])
    qc["secs"] = round(time.time() - t0, 1)
    (OUT / "qc").mkdir(parents=True, exist_ok=True)
    f = OUT / "qc" / f"{lid}.json"
    f.with_suffix(".tmp").write_text(json.dumps(qc), encoding="utf-8"); f.with_suffix(".tmp").replace(f)
    return lid, qc["status"]


def detect(workers, redo):
    from concurrent.futures import ProcessPoolExecutor, as_completed
    ids = sorted(p.name for p in WORK.iterdir() if p.is_dir()) if WORK.exists() else []
    todo = [i for i in ids if redo or not (OUT / "qc" / f"{i}.json").exists()]
    print(f"{len(ids)} surgeries with ECG chunks, {len(todo)} to process", flush=True)
    done = 0
    with ProcessPoolExecutor(workers) as ex:
        for f in as_completed([ex.submit(one, i) for i in todo]):
            lid, st = f.result(); done += 1
            if done % 200 == 0 or st.startswith("error"):
                print(f"  {done}/{len(todo)} {st}", flush=True)
    merge()


def merge():
    import pandas as pd
    rows = []
    for p in sorted((OUT / "qc").glob("*.json")):
        try:
            rows.append(json.loads(p.read_text(encoding="utf-8")))
        except (ValueError, OSError):
            p.unlink(missing_ok=True)
    if not rows:
        print("no QC files"); return
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "prep_qc.csv", index=False)
    print(f"{len(df)} surgeries in prep_qc.csv; status:", df["status"].value_counts().to_dict())
    ok = df[df["status"] == "ok"]
    if len(ok):
        print("usable minutes median:", round(ok["usable_min"].median(), 1), "| valid share median:", round(ok["valid_frac"].median(), 3),
              "| flagged share median/90th:", round(ok["frac_ectopic"].median(), 4), round(ok["frac_ectopic"].quantile(0.9), 4),
              "| AF share > 5%:", int((ok["af_share"].fillna(0) > 0.05).sum()), "| seconds median:", round(ok["secs"].median(), 1))


def selftest():
    import beats
    rng = np.random.default_rng(1)
    n = int(600 * FS); t = np.arange(n) / FS
    rr = 0.8 + 0.03 * np.sin(2 * np.pi * 0.25 * np.arange(800))
    beats_t = np.cumsum(rr); beats_t = beats_t[beats_t < 600]
    ecg = np.zeros(n)
    for b in beats_t:
        ecg += 800 * np.exp(-0.5 * ((t - b) / 0.012) ** 2)
    ecg += rng.normal(0, 10, n)
    x = np.round(ecg).astype("<i2")
    chunks = x[: (n // 180) * 180].reshape(-1, 180)
    enc = [base64.b64encode(c.tobytes()).decode() for c in chunks]
    dec = np.vstack([decode(e) for e in enc])
    assert np.array_equal(dec, chunks), "decode"
    fill = (np.where(np.arange(180) % 2 == 0, 1, -1) * 40 + 12).astype("<i2")
    assert usable(dec[3]) and not usable(fill) and not usable(np.zeros(180, "<i2")), "chunk screen"
    pk = beats.detect_rpeaks_fast(dec.ravel().astype(float), FS)
    m = beats.match_peaks(beats_t[beats_t < len(dec.ravel()) / FS], pk)
    e = m.pop("err_ms")
    print("selftest ok: decoding exact, fill and flat chunks rejected; detection at 120 Hz:", m, f"| timing error SD {np.std(e):.2f} ms")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["md5", "extract", "detect", "merge", "selftest"])
    ap.add_argument("archive", nargs="?")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--redo", action="store_true")
    a = ap.parse_args()
    if a.cmd == "md5":
        md5(a.archive)
    elif a.cmd == "extract":
        extract(a.archive)
    elif a.cmd == "detect":
        detect(a.workers, a.redo)
    elif a.cmd == "merge":
        merge()
    else:
        selftest()
