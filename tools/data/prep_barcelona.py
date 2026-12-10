"""Barcelona surgical-ICU recordings (.vital files, ECG_WAV at up to 500 Hz) -> NN-interval recordings and one QC line per recording; ICU feasibility, quality and reliability only (no outcomes exist).

    python -I tools/data/prep_barcelona.py [--workers 3] [--limit N] [--merge]

The random sample of files (tools/data/data_manifest.json, batch 10) is processed. Per recording: the unified ECG_WAV track is read at 500 Hz with the vitaldb package, gaps are bridged by linear interpolation
(share of missing samples reported as nan_share), R peaks by the vectorised detector of beats.py (validated on the VitalDB annotations), intervals screened by the 20% rule. Output data/barcelona/<id>.csv with
time (s from the start of the recording) and rri. QC: status, duration_h, n_beats, n_nn, valid_frac, frac_ectopic (= flagged-interval share), max_gap_s, nan_share, af_share (AF screen of af_screen.py), secs.
"""
import argparse, json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
RAW = ROOT / "data-raw" / "barcelona" / "vitals"
OUT = ROOT / "data" / "barcelona"
FS = 500.0


def one(path):
    import numpy as np, pandas as pd, vitaldb, beats, af_screen
    rid = Path(path).stem.replace("vitals_", "")
    qc_file = OUT / "qc" / f"{rid}.json"
    if qc_file.exists():
        return rid, "skipped"
    t0 = time.time()
    qc = dict(record=rid)
    try:
        vf = vitaldb.VitalFile(str(path))
        names = vf.get_track_names()
        if "ECG_WAV" not in names:
            qc.update(status="no ECG_WAV track")
        else:
            df = vf.to_pandas(["ECG_WAV"], interval=1.0 / FS, return_datetime=False)
            x = df["ECG_WAV"].to_numpy(dtype=float)
            nan = ~np.isfinite(x)
            qc["nan_share"] = float(nan.mean())
            if (~nan).sum() < 60 * FS:
                qc.update(status="less than one minute of ECG")
            else:
                first, last = np.flatnonzero(~nan)[[0, -1]]
                x = x[first:last + 1]
                nan = ~np.isfinite(x)
                x = np.interp(np.arange(len(x)), np.flatnonzero(~nan), x[~nan])
                peaks = beats.detect_rpeaks_fast(x, FS)
                tt, rr, q = beats.rr_nn(peaks)
                flagged = []
                if len(peaks) > 60:
                    thr = json.loads((ROOT / "tools" / "data" / "af_screen_model.json").read_text())["threshold"]
                    for s in np.arange(peaks[0], peaks[-1] - 60, 30.0):
                        m = (peaks >= s) & (peaks < s + 60)
                        rrw = np.diff(peaks[m])
                        if m.sum() >= 30 and not ((rrw > 3.0).any() or (rrw < 0.2).any()):
                            p = af_screen.score_windows([rrw])[0]
                            if np.isfinite(p):
                                flagged.append(float(p >= thr))
                OUT.mkdir(parents=True, exist_ok=True)
                pd.DataFrame({"time": tt, "rri": rr}).to_csv(OUT / f"{rid}.csv", index=False, float_format="%.4f")
                qc.update(status="ok" if len(rr) >= 60 else "too few NN intervals", frac_ectopic=q["frac_flagged"], af_share=float(np.mean(flagged)) if flagged else None,
                          **{k: q[k] for k in ("n_beats", "n_nn", "valid_frac", "max_gap_s", "duration_h")})
    except Exception as e:
        qc.update(status=f"error: {type(e).__name__}: {e}"[:200])
    qc["secs"] = round(time.time() - t0, 1)
    (OUT / "qc").mkdir(parents=True, exist_ok=True)
    (qc_file.with_suffix(".tmp")).write_text(json.dumps(qc), encoding="utf-8"); qc_file.with_suffix(".tmp").replace(qc_file)
    return rid, qc["status"]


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
    print(f"{len(df)} recordings in prep_qc.csv; status:", df["status"].value_counts().to_dict())
    ok = df[df["status"] == "ok"]
    if len(ok):
        print("duration (h) median:", round(ok["duration_h"].median(), 2), "| valid share median/10th pct:", round(ok["valid_frac"].median(), 3), round(ok["valid_frac"].quantile(0.1), 3),
              "| flagged-interval share median/90th pct:", round(ok["frac_ectopic"].median(), 4), round(ok["frac_ectopic"].quantile(0.9), 4), "| seconds per recording median:", round(ok["secs"].median(), 1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.merge:
        merge()
        sys.exit(0)
    files = sorted(RAW.glob("vitals_*.vital"))
    todo = [p for p in files if not (OUT / "qc" / f"{p.stem.replace('vitals_', '')}.json").exists() and not (RAW / (p.name + ".part")).exists()]
    if a.limit:
        todo = todo[: a.limit]
    print(f"{len(files)} files present, {len(todo)} to process", flush=True)
    n = 0
    with ProcessPoolExecutor(a.workers) as ex:
        for f in as_completed([ex.submit(one, str(p)) for p in todo]):
            rid, st = f.result()
            n += 1
            if n % 25 == 0 or st.startswith("error"):
                print(f"  {n}/{len(todo)} {rid} {st}", flush=True)
    merge()
