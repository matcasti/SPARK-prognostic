"""MUSIC Holter records (data-raw/music/Holter_ECG/Pxxxx.dat/.hea, WFDB, 3 leads, 200 Hz) -> NN-interval recordings (data/music/<id>.csv with time, rri) and one QC line per record.

    python -I tools/data/prep_music.py [--workers 6] [--limit N] [--ids P0001,P0002] [--detector fast|xqrs] [--delete-raw]
    python -I tools/data/prep_music.py --merge          writes data/music/prep_qc.csv from the per-record QC files

Resumable (a record with its QC file is skipped); only records whose .dat is complete (no .part, size at least header samples x leads x 2 bytes) are processed, so it can run while the download is still going.
Per record: the best lead is chosen on a 10-minute probe taken from the middle of the recording (fewest implausible intervals), the whole lead is read, R peaks come from the detector (default: the vectorised one
of beats.py; xqrs is the slow reference), intervals are screened by the 20% rule of beats.rr_nn. QC fields: status, fs, lead, n_leads, duration_h, n_beats, n_nn, valid_frac, frac_ectopic (= the share of
intervals the NN screen flags: a proxy, there are no beat annotations), max_gap_s, secs. No outcome and no clinical variable is read here. --delete-raw removes the .dat after a successful record.
"""
import argparse, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
RAW = ROOT / "data-raw" / "music" / "Holter_ECG"
OUT = ROOT / "data" / "music"


def one(rid, detector, delete_raw):
    import numpy as np, pandas as pd, wfdb, beats
    t0 = time.time()
    qc_file = OUT / "qc" / f"{rid}.json"
    if qc_file.exists():
        return rid, "skipped"
    det = beats.detect_rpeaks_fast if detector == "fast" else beats.detect_rpeaks
    try:
        h = wfdb.rdheader(str(RAW / rid))
        fs, n, nsig = float(h.fs), int(h.sig_len), int(h.n_sig)
        qc = dict(record=rid, fs=fs, n_leads=nsig, sig_len=n, detector=detector)
        mid = n // 2
        probe = wfdb.rdrecord(str(RAW / rid), sampfrom=mid, sampto=min(n, mid + int(600 * fs))).p_signal
        scores = []
        for j in range(nsig):
            p = det(probe[:, j], fs)
            scores.append(beats.rr_nn(p)[2]["valid_frac"] if p.size > 3 else 0.0)
        j = int(np.argmax(scores))
        sig = wfdb.rdrecord(str(RAW / rid), channels=[j]).p_signal[:, 0]
        peaks = det(sig, fs)
        tt, rr, q = beats.rr_nn(peaks)
        OUT.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"time": tt, "rri": rr}).to_csv(OUT / f"{rid}.csv", index=False, float_format="%.4f")
        qc.update(status="ok" if len(rr) >= 60 else "too few NN intervals", lead=j, probe_scores=[round(s, 3) for s in scores], frac_ectopic=q["frac_flagged"], **{k: q[k] for k in ("n_beats", "n_nn", "valid_frac", "max_gap_s", "duration_h")})
    except Exception as e:  # one bad record never stops the others
        qc = dict(record=rid, status=f"error: {type(e).__name__}: {e}"[:200])
    qc["secs"] = round(time.time() - t0, 1)
    (OUT / "qc").mkdir(parents=True, exist_ok=True)
    (qc_file.with_suffix(".tmp")).write_text(json.dumps(qc), encoding="utf-8"); qc_file.with_suffix(".tmp").replace(qc_file)
    if delete_raw and qc.get("status") == "ok":
        (RAW / f"{rid}.dat").unlink(missing_ok=True)
    return rid, qc["status"]


def ready(rid):
    hea, dat = RAW / f"{rid}.hea", RAW / f"{rid}.dat"
    if not (hea.exists() and dat.exists()):
        return False
    first = hea.read_text().split("\n")[0].split()
    try:
        return dat.stat().st_size >= int(first[3]) * int(first[1]) * 2        # some files carry padding beyond samples x leads x 2 bytes
    except (IndexError, ValueError):
        return False


def read_qc(p):
    """A QC file cut short by a crash or a restart is deleted (the record is processed again) instead of stopping the merge."""
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        p.unlink(missing_ok=True)
        return None


def merge():
    import pandas as pd
    rows = [q for q in (read_qc(p) for p in sorted((OUT / "qc").glob("*.json"))) if q is not None]
    df = pd.DataFrame(rows)
    if "probe_scores" in df:
        df["probe_scores"] = df["probe_scores"].astype(str)
    df.to_csv(OUT / "prep_qc.csv", index=False)
    print(f"{len(df)} records in prep_qc.csv; status:", df["status"].value_counts().to_dict())
    ok = df[df["status"] == "ok"]
    if len(ok):
        print("duration (h) median:", round(ok["duration_h"].median(), 2), "| valid share median/10th pct:", round(ok["valid_frac"].median(), 3), round(ok["valid_frac"].quantile(0.1), 3),
              "| flagged-interval share median/90th pct:", round(ok["frac_ectopic"].median(), 4), round(ok["frac_ectopic"].quantile(0.9), 4), "| seconds per record median:", round(ok["secs"].median(), 1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--ids")
    ap.add_argument("--detector", choices=["fast", "xqrs"], default="fast")
    ap.add_argument("--delete-raw", action="store_true")
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.merge:
        merge()
        sys.exit(0)
    ids = a.ids.split(",") if a.ids else sorted(p.stem for p in RAW.glob("P*.hea"))
    todo = [r for r in ids if ready(r) and not (OUT / "qc" / f"{r}.json").exists()]
    if a.limit:
        todo = todo[: a.limit]
    print(f"{len(ids)} records listed, {len(todo)} complete and not yet processed", flush=True)
    done = 0
    with ProcessPoolExecutor(a.workers) as ex:
        futs = [ex.submit(one, r, a.detector, a.delete_raw) for r in todo]
        for f in as_completed(futs):
            rid, st = f.result()
            done += 1
            if done % 20 == 0 or st.startswith("error"):
                print(f"  {done}/{len(todo)} {rid} {st}", flush=True)
    merge()
