"""VitalDB ECG II tracks (data-raw/vitaldb/ecg/<case>.gz; 500 Hz, one value per sample on a regular grid from time 0) -> NN-interval recordings of the perioperative window and one QC line per case.

    python -I tools/data/prep_vitaldb.py [--workers 3] [--limit N] [--ids 12,13] [--merge] [--fs 120]

Window (config.R domains$or): the 2 hours that end 10 minutes before the end of anaesthesia (`aneend` of data-raw/vitaldb/cases.csv, seconds on the track clock), i.e. [aneend - 130 min, aneend - 10 min];
a case whose anaesthesia is shorter uses the part of the window after its start (`anestart`). Output data/vitaldb/<case>.csv with time (s from the start of the window) and rri. Detection: the vectorised detector of beats.py
(validated on the VitalDB annotations); intervals screened by the 20% rule; the AF/flutter screen of af_screen.py (conservative exclusion) is run on 60-s windows of the raw intervals and reported as af_share.
With --fs 120 the ECG is first resampled to 120 Hz (polyphase, factor 6/25, with its anti-alias filter), the rate of the MOVER monitor ECG, and the output goes to data/vitaldb_120/
(robustness of the perioperative results to the sampling rate).
QC fields: status, window_h, n_beats, n_nn, valid_frac, frac_ectopic (= share of intervals flagged by the NN screen), af_share, nan_share (share of the window without signal), secs. No outcome is read here.
"""
import argparse, json, os, sys, time, gzip, io
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
FS = 500.0
FS_OUT = float(os.environ.get("VITALDB_FS", "500"))     # set by --fs; read from the environment so that worker processes see it
OUT = ROOT / "data" / ("vitaldb" if FS_OUT == FS else "vitaldb_120")
WIN_H, LAST_MIN = 2.0, 10.0


def one(case):
    import numpy as np, pandas as pd, beats, af_screen
    t0 = time.time()
    qc_file = OUT / "qc" / f"{case:04d}.json"
    if qc_file.exists():
        return case, "skipped"
    qc = dict(record=f"{case:04d}")
    try:
        cs = pd.read_csv(ROOT / "data-raw" / "vitaldb" / "cases.csv", encoding="utf-8-sig", usecols=["caseid", "anestart", "aneend"])
        r = cs[cs["caseid"] == case].iloc[0]
        end = float(r["aneend"]) - LAST_MIN * 60
        start = max(end - WIN_H * 3600, float(r["anestart"]))
        qc.update(window_start_s=start, window_end_s=end)
        v = pd.read_csv(io.BytesIO(gzip.decompress((ROOT / "data-raw" / "vitaldb" / "ecg" / f"{case:04d}.gz").read_bytes())), usecols=[1], dtype="float32").iloc[:, 0].to_numpy()
        a, b = int(max(0, start * FS)), int(min(len(v), end * FS))
        if b - a < 30 * 60 * FS:
            qc.update(status="window shorter than 30 minutes or outside the track", window_h=(b - a) / FS / 3600)
        else:
            x = v[a:b].astype(float)
            nan = ~np.isfinite(x)
            qc["nan_share"] = float(nan.mean())
            x = np.interp(np.arange(len(x)), np.flatnonzero(~nan), x[~nan]) if (~nan).sum() > 1000 else np.zeros_like(x)
            fs = FS
            if FS_OUT != FS:
                from scipy.signal import resample_poly
                x, fs = resample_poly(x, 6, 25), 120.0
            peaks = beats.detect_rpeaks_fast(x, fs)
            tt, rr, q = beats.rr_nn(peaks)
            raw_rr = np.diff(peaks)
            # AF screen on 60-s windows of the raw intervals
            pk_t = peaks
            flagged = []
            for s in np.arange(pk_t[0], pk_t[-1] - 60, 30.0) if len(pk_t) > 60 else []:
                m = (pk_t >= s) & (pk_t < s + 60)
                rrw = np.diff(pk_t[m])
                if m.sum() >= 30 and not ((rrw > 3.0).any() or (rrw < 0.2).any()):
                    p = af_screen.score_windows([rrw])[0]
                    if np.isfinite(p):
                        flagged.append(float(p >= json.loads((ROOT / "tools" / "data" / "af_screen_model.json").read_text())["threshold"]))
            OUT.mkdir(parents=True, exist_ok=True)
            pd.DataFrame({"time": tt, "rri": rr}).to_csv(OUT / f"{case:04d}.csv", index=False, float_format="%.4f")
            qc.update(status="ok" if len(rr) >= 60 else "too few NN intervals", window_h=float((b - a) / FS / 3600), duration_h=float((b - a) / FS / 3600), frac_ectopic=q["frac_flagged"], af_share=float(np.mean(flagged)) if flagged else None,
                      af_windows=len(flagged), **{k: q[k] for k in ("n_beats", "n_nn", "valid_frac", "max_gap_s")})
    except Exception as e:
        qc.update(status=f"error: {type(e).__name__}: {e}"[:200])
    qc["secs"] = round(time.time() - t0, 1)
    (OUT / "qc").mkdir(parents=True, exist_ok=True)
    (qc_file.with_suffix(".tmp")).write_text(json.dumps(qc), encoding="utf-8"); qc_file.with_suffix(".tmp").replace(qc_file)
    return case, qc["status"]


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
    df.to_csv(OUT / "prep_qc.csv", index=False)
    print(f"{len(df)} cases in prep_qc.csv; status:", df["status"].value_counts().to_dict())
    ok = df[df["status"] == "ok"]
    if len(ok):
        print("window (h) median:", round(ok["window_h"].median(), 2), "| valid share median/10th pct:", round(ok["valid_frac"].median(), 3), round(ok["valid_frac"].quantile(0.1), 3),
              "| flagged-interval share median/90th pct:", round(ok["frac_ectopic"].median(), 4), round(ok["frac_ectopic"].quantile(0.9), 4), "| AF share > 5%:", int((ok["af_share"] > 0.05).sum()), "| seconds per case median:", round(ok["secs"].median(), 1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--ids")
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--fs", type=float, default=500.0, help="detect at this rate (500 or 120)")
    a = ap.parse_args()
    assert a.fs in (500.0, 120.0), "only 500 or 120 Hz"
    os.environ["VITALDB_FS"] = str(int(a.fs))
    FS_OUT, OUT = a.fs, ROOT / "data" / ("vitaldb" if a.fs == FS else "vitaldb_120")
    if a.merge:
        merge()
        sys.exit(0)
    have = sorted(int(p.stem) for p in (ROOT / "data-raw" / "vitaldb" / "ecg").glob("*.gz"))
    ids = [int(i) for i in a.ids.split(",")] if a.ids else have
    todo = [c for c in ids if c in set(have) and not (OUT / "qc" / f"{c:04d}.json").exists()]
    if a.limit:
        todo = todo[: a.limit]
    print(f"{len(have)} tracks present, {len(todo)} to process", flush=True)
    done = 0
    with ProcessPoolExecutor(a.workers) as ex:
        futs = [ex.submit(one, c) for c in todo]
        for f in as_completed(futs):
            c, st = f.result()
            done += 1
            if done % 50 == 0 or st.startswith("error"):
                print(f"  {done}/{len(todo)} {c} {st}", flush=True)
    merge()
