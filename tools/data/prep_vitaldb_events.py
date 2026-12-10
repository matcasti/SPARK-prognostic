"""VitalDB perturbation segments for the STATE descriptors (G4, README.md): the ECG around anaesthesia induction, incision and emergence -> RR series with the clock preserved.

    python -I tools/data/prep_vitaldb_events.py [--workers 2] [--limit N] [--ids 12,13] [--merge]

Events and windows (seconds on the track clock; fixed here before any outcome is examined). Induction is NOT used: `anestart` is before the start of the recording (median 583 s before it; 82 of 6,388 cases
have it after 8 minutes of signal), so the induction itself is not in the ECG.
  incision   T = opstart    rest [T-10 min, T-2 min]  perturbation [T, T+5 min]   follow-up to T+15 min
  emergence  T = aneend     rest [T-25 min, T-15 min] perturbation [T-10 min, T]  no follow-up (the time origin of the prediction is aneend)
Output data/vitaldb_events/<case>_<event>.csv with time (s from the segment start, the end of each interval) and rri; intervals flagged by the 20% rule are replaced by the local median so that the clock is preserved
(the STATE windows are defined in clock time). QC per segment: status, rest_valid_frac, pert_valid_frac, max_gap_s, nan_share. A segment is usable when the rest window holds at least 3 minutes of valid intervals and no gap above 10 s
lies in the rest or perturbation window. No outcome is read here.
"""
import argparse, gzip, io, json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
OUT = ROOT / "data" / "vitaldb_events"
FS = 500.0
M = 60.0
EVENTS = {  # name: (column, rest, perturbation, end)  all offsets in seconds relative to T
    "incision": ("opstart", (-10 * M, -2 * M), (0.0, 5 * M), 15 * M),
    "emergence": ("aneend", (-25 * M, -15 * M), (-10 * M, 0.0), 0.0)}


def one(case):
    import numpy as np, pandas as pd, beats
    t_start = time.time()
    done = OUT / "qc" / f"{case:04d}.json"
    if done.exists():
        return case, "skipped"
    rows = []
    try:
        cs = pd.read_csv(ROOT / "data-raw" / "vitaldb" / "cases.csv", encoding="utf-8-sig", usecols=["caseid", "anestart", "opstart", "aneend"])
        r = cs[cs["caseid"] == case].iloc[0]
        v = pd.read_csv(io.BytesIO(gzip.decompress((ROOT / "data-raw" / "vitaldb" / "ecg" / f"{case:04d}.gz").read_bytes())), usecols=[1], dtype="float32").iloc[:, 0].to_numpy()
        OUT.mkdir(parents=True, exist_ok=True)
        for ev, (col, rest, pert, end) in EVENTS.items():
            q = dict(case=case, event=ev)
            T = float(r[col])
            s0, s1 = T + rest[0], T + end if end else T
            a, b = int(max(0, s0 * FS)), int(min(len(v), s1 * FS))
            if not np.isfinite(T) or b - a < 10 * M * FS or s0 < 0:
                q.update(status="segment outside the track or too short"); rows.append(q); continue
            x = v[a:b].astype(float)
            nan = ~np.isfinite(x)
            q["nan_share"] = float(nan.mean())
            if (~nan).sum() < 1000:
                q.update(status="no signal"); rows.append(q); continue
            x = np.interp(np.arange(len(x)), np.flatnonzero(~nan), x[~nan])
            pk = beats.detect_rpeaks_fast(x, FS)
            if len(pk) < 100:
                q.update(status="too few beats"); rows.append(q); continue
            rr = np.diff(pk)
            tt = pk[1:]                                                                  # end of each interval, s from the segment start
            med = np.array([np.median(rr[max(0, i - 5): i + 6]) for i in range(len(rr))])
            flag = ~((rr >= 0.25) & (rr <= 2.5) & (np.abs(rr - med) <= 0.2 * med))
            rr_f = np.where(flag, med, rr)
            # re-time: the filled series keeps the original beat times only approximately, so rebuild times as the cumulative sum from the first beat
            t_fill = pk[0] + np.cumsum(rr_f)
            gap = float(rr.max())
            rs, re = rest[0] - rest[0], rest[1] - rest[0]
            ps, pe = pert[0] - rest[0], pert[1] - rest[0]
            in_rest, in_pert = (t_fill >= rs) & (t_fill < re), (t_fill >= ps) & (t_fill < pe)
            rest_valid = float(np.sum(rr_f[in_rest & ~flag]) / (re - rs)) if (re - rs) > 0 else 0.0
            pert_valid = float(np.sum(rr_f[in_pert & ~flag]) / (pe - ps)) if (pe - ps) > 0 else 0.0
            big_gap = bool(((rr > 10.0) & (in_rest | in_pert)).any())
            ok = rest_valid * (re - rs) >= 3 * M and not big_gap
            pd.DataFrame({"time": t_fill, "rri": rr_f}).to_csv(OUT / f"{case:04d}_{ev}.csv", index=False, float_format="%.4f")
            q.update(status="ok" if ok else ("gap above 10 s in the rest or perturbation window" if big_gap else "rest window with less than 3 minutes of valid intervals"), rest_valid_frac=rest_valid, pert_valid_frac=pert_valid,
                     max_gap_s=gap, flagged_share=float(flag.mean()), segment_s=float(s1 - s0), rest_start=0.0, rest_end=float(re - rs), pert_start=float(ps), pert_end=float(pe))
            rows.append(q)
    except Exception as e:
        rows.append(dict(case=case, event="all", status=f"error: {type(e).__name__}: {e}"[:200]))
    (OUT / "qc").mkdir(parents=True, exist_ok=True)
    done.with_suffix(".tmp").write_text(json.dumps(rows), encoding="utf-8"); done.with_suffix(".tmp").replace(done)
    return case, f"{sum(1 for q in rows if q.get('status') == 'ok')} ok of {len(rows)} ({time.time() - t_start:.0f} s)"


def read_qc(p):
    """A QC file cut short by a crash or a restart is deleted (the record is processed again) instead of stopping the merge."""
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (ValueError, OSError):
        p.unlink(missing_ok=True)
        return None


def merge():
    import pandas as pd
    rows = []
    for p in sorted((OUT / "qc").glob("*.json")):
        rows += (read_qc(p) or [])
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "prep_qc.csv", index=False)
    print(f"{df['case'].nunique()} cases; segments by event and status:")
    print(df.groupby(["event", "status"]).size().to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--ids")
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.merge:
        merge()
        sys.exit(0)
    have = sorted(int(p.stem) for p in (ROOT / "data-raw" / "vitaldb" / "ecg").glob("*.gz"))
    ids = [int(i) for i in a.ids.split(",")] if a.ids else have
    todo = [c for c in ids if c in set(have) and not (OUT / "qc" / f"{c:04d}.json").exists()]
    if a.limit:
        todo = todo[: a.limit]
    print(f"{len(have)} tracks, {len(todo)} to process", flush=True)
    n = 0
    with ProcessPoolExecutor(a.workers) as ex:
        for f in as_completed([ex.submit(one, c) for c in todo]):
            c, st = f.result()
            n += 1
            if n % 100 == 0 or "error" in st:
                print(f"  {n}/{len(todo)} {c} {st}", flush=True)
    merge()
