"""Validation of the R-peak detector against the expert annotations of the VitalDB Arrhythmia Database (482 cases), at the native 500 Hz and down-sampled to 200 Hz (the rate of the Holter data).

    python -I tools/checks/validate_beats.py [--workers 3] [--limit N] [--detector fast|xqrs]

Inputs: data-raw/vitaldb/ecg/<case>.gz (ECG II, tracks downloaded by tools/data/fetch.py batch 8), data-raw/vitaldb_arrhythmia/{metadata.csv, Annotation_Files/}. For each case the annotated analysis window is cut, the detector is run, and detections are
matched one-to-one to the annotated R peaks within 150 ms. Detections outside the annotated coverage (gaps of more than 3 s between annotated beats, i.e. segments labelled noise) are ignored, not counted as false positives.
Metrics per case and rhythm group (the rhythm label of the reference beat): sensitivity, PPV, signed timing error (ms) and the error of the RR interval between consecutive matched beats (ms).
Criteria, fixed before the first run: in normal sinus rhythm at 200 Hz, pooled sensitivity >= 0.97, pooled PPV >= 0.97 and median |RR error| <= 8 ms.
Writes results/patient_level/detector_validation_cases.csv (per case) and results/checks/detector_validation_summary.json (pooled numbers, the verdict).
"""
import argparse, gzip, io, json, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
CRIT = dict(sens=0.97, ppv=0.97, median_abs_rr_err_ms=8.0)


def load_window(case, t0, t1, pad=5.0, fs=500):
    import numpy as np, pandas as pd
    raw = (ROOT / "data-raw" / "vitaldb" / "ecg" / f"{case:04d}.gz").read_bytes()
    d = pd.read_csv(io.BytesIO(gzip.decompress(raw)), usecols=[1], dtype="float64")  # the Time column is filled only at a few rows: the samples are on a regular 500 Hz grid from time 0
    v = d.iloc[:, 0].to_numpy(dtype=float)
    t = np.arange(len(v)) / float(fs)
    m = (t >= t0 - pad) & (t <= t1 + pad)
    t, v = t[m], v[m]
    if t.size < 100:
        return None, None
    n = int(round((t[-1] - t[0]) * fs)) + 1
    grid = t[0] + np.arange(n) / fs
    ok = np.isfinite(v)
    if ok.sum() < 100:
        return None, None
    return grid, np.interp(grid, t[ok], v[ok])  # short gaps are bridged by interpolation; long gaps are outside the annotated coverage anyway


def coverage_mask(ref, times, max_gap=3.0):
    import numpy as np
    keep = np.zeros(len(times), bool)
    for a, b in zip(ref[:-1], ref[1:]):
        if b - a <= max_gap:
            keep |= (times >= a - 0.3) & (times <= b + 0.3)
    return keep


def local_offsets(ref, peaks, win=60.0, hop=30.0, span=1.5, bin_s=0.01):
    """Offset (s) to add to each annotated time so that it lines up with the detections, per window of the recording."""
    import numpy as np
    out = np.zeros(len(ref))
    if not len(peaks) or not len(ref):
        return out
    centres = np.arange(ref[0], ref[-1] + hop, hop)
    offs = np.full(len(centres), np.nan)
    edges = np.arange(-span, span + bin_s, bin_s)
    for i, c in enumerate(centres):
        r = ref[(ref >= c - win / 2) & (ref < c + win / 2)]
        if len(r) < 15:
            continue
        d = peaks[(peaks >= r[0] - span) & (peaks <= r[-1] + span)]
        diff = (d[None, :] - r[:, None]).ravel()
        diff = diff[np.abs(diff) <= span]
        if diff.size < 15:
            continue
        h, _ = np.histogram(diff, bins=edges)
        h = np.convolve(h, np.ones(3), mode="same")
        k = int(np.argmax(h))
        centre = (edges[k] + edges[k + 1]) / 2
        near = diff[np.abs(diff - centre) <= 0.03]
        offs[i] = float(np.median(near)) if near.size else centre
    ok = np.isfinite(offs)
    if not ok.any():
        return out
    idx = np.argmin(np.abs(ref[:, None] - centres[None, ok]), axis=1) if len(ref) * ok.sum() < 5e7 else np.searchsorted(centres[ok], ref).clip(0, ok.sum() - 1)
    return offs[ok][idx]


def match_all(ref, det, tol=0.15):
    """Greedy one-to-one matching; returns (ref_matched bool array, det_index of each matched ref or -1, det_matched bool array)."""
    import numpy as np
    used = np.zeros(len(det), bool)
    rm = np.zeros(len(ref), bool)
    di = -np.ones(len(ref), int)
    for k, r in enumerate(ref):
        i = np.searchsorted(det, r)
        cand = [j for j in (i - 1, i) if 0 <= j < len(det) and not used[j] and abs(det[j] - r) <= tol]
        if cand:
            j = min(cand, key=lambda j: abs(det[j] - r))
            used[j], rm[k], di[k] = True, True, j
    return rm, di, used


def one(case, detector):
    """Detections are matched to ALL annotated beats (any rhythm), so an ectopic beat that the detector finds is not a false positive of the sinus group; the groups are then judged separately:
    sensitivity = matched reference beats of the group / reference beats of the group; PPV = detections matched to a reference beat of the group / detections whose nearest reference beat is in the group."""
    import numpy as np, pandas as pd, beats
    from scipy.signal import resample_poly
    det = beats.detect_rpeaks_fast if detector == "fast" else beats.detect_rpeaks
    md = pd.read_csv(ROOT / "data-raw" / "vitaldb_arrhythmia" / "metadata.csv")
    r = md[md["case_id"] == case].iloc[0]
    ann = pd.read_csv(ROOT / "data-raw" / "vitaldb_arrhythmia" / "Annotation_Files" / f"Annotation_file_{case}.csv").sort_values("time_second")
    t0, t1 = float(r["analysis_start_time_sec"]), float(r["analysis_end_time_sec"])
    grid, sig = load_window(case, t0, t1)
    if grid is None:
        return [dict(case=case, status="no ECG in window")]
    ref = ann["time_second"].to_numpy(float)
    sinus = (ann["rhythm_label"].isin(["N", "Normal Sinus Rhythm"]) & ~ann["bad_signal_quality"].astype(str).eq("True")).to_numpy()
    rows = []
    for fs_out in (500, 200):
        x = sig if fs_out == 500 else resample_poly(sig, 2, 5)
        peaks = det(x, float(fs_out)) + grid[0]
        # The annotation clock and the sample clock of the ECG track differ by an offset that is constant over stretches but changes between them (-0.4 to +0.4 s across and within cases, e.g. after a noise
        # segment). It is estimated per 60-s window (hop 30 s) as the peak of the histogram of all detection-minus-annotation time differences within +-1.5 s (10-ms bins), which also works when the offset
        # is larger than half an RR interval, and added to the reference times. In a perfectly regular rhythm the offset is known only modulo the RR interval, which does not change the matching.
        # It does not touch RR intervals and is reported (offset_s, offset_range_s).
        peaks = np.sort(peaks)
        loc = local_offsets(ref, peaks)
        ref_adj = ref + loc
        offset = float(np.median(loc))
        cov = coverage_mask(ref_adj, peaks)
        dc = peaks[cov]
        rm, di, dmatched = match_all(ref_adj, dc)
        nearest_ref = np.array([np.argmin(np.abs(ref_adj - p)) for p in dc]) if len(dc) else np.array([], int)
        for grp, rsel in (("sinus", sinus), ("all", np.ones(len(ref), bool))):
            if rsel.sum() < 20:
                continue
            tp_ref = int((rm & rsel).sum()); n_ref = int(rsel.sum())
            dsel = rsel[nearest_ref] if len(dc) else np.array([], bool)
            tp_det = int((dmatched & dsel).sum()); n_det = int(dsel.sum())
            e = np.array([(dc[di[k]] - ref_adj[k]) * 1000 for k in np.where(rm & rsel)[0]])
            rr_err = []
            for k in np.where(rm[:-1] & rm[1:] & rsel[:-1] & rsel[1:] & (np.diff(ref_adj) < 3.0))[0]:
                rr_err.append(abs((dc[di[k + 1]] - dc[di[k]]) - (ref_adj[k + 1] - ref_adj[k])) * 1000)
            rr_err = np.array(rr_err)
            rows.append(dict(case=case, status="ok", fs=fs_out, rhythm=grp, offset_s=offset, offset_range_s=float(loc.max() - loc.min()), n_ref=n_ref, tp=tp_ref, fn=n_ref - tp_ref, fp=n_det - tp_det, n_det=n_det, err_ms_median=float(np.median(e)) if e.size else None,
                             rr_err_abs_median_ms=float(np.median(rr_err)) if rr_err.size else None, rr_err_abs_p95_ms=float(np.percentile(rr_err, 95)) if rr_err.size else None, rr_err_n=int(rr_err.size),
                             rr_err_abs_sum_samples=[float(v) for v in rr_err[:2000]]))
    return rows


def summarise(df, detector):
    import numpy as np
    out = dict(detector=detector, criteria=CRIT, n_cases=int(df["case"].nunique()))
    o = df.drop_duplicates("case")["offset_s"]
    out["annotation_clock_offset_s"] = dict(median=float(o.median()), p05=float(o.quantile(0.05)), p95=float(o.quantile(0.95)))
    for fs in (500, 200):
        for grp in ("sinus", "all"):
            d = df[(df["fs"] == fs) & (df["rhythm"] == grp)]
            if not len(d):
                continue
            tp, fp, fn = int(d["tp"].sum()), int(d["fp"].sum()), int(d["fn"].sum())
            errs = np.concatenate([np.array(x) for x in d["rr_err_abs_sum_samples"] if len(x)]) if d["rr_err_abs_sum_samples"].map(len).sum() else np.array([])
            out[f"fs{fs}_{grp}"] = dict(cases=int(len(d)), beats=int(d["n_ref"].sum()), sensitivity=tp / max(1, tp + fn), ppv=tp / max(1, tp + fp), median_abs_rr_err_ms=float(np.median(errs)) if errs.size else None,
                                        p95_abs_rr_err_ms=float(np.percentile(errs, 95)) if errs.size else None, cases_sens_below_0_9=int(((d["tp"] / (d["tp"] + d["fn"]).clip(lower=1)) < 0.9).sum()))
    s = out.get("fs200_sinus")
    out["gate_g2_pass"] = bool(s and s["sensitivity"] >= CRIT["sens"] and s["ppv"] >= CRIT["ppv"] and s["median_abs_rr_err_ms"] is not None and s["median_abs_rr_err_ms"] <= CRIT["median_abs_rr_err_ms"])
    return out


if __name__ == "__main__":
    import pandas as pd
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--split", choices=["dev", "test", "all"], default="all", help="dev = cases with id divisible by 5 (about a fifth, used to tune the detector); test = the rest (the criteria are judged here)")
    ap.add_argument("--detector", choices=["fast", "xqrs"], default="fast")
    a = ap.parse_args()
    cases = sorted(int(p.stem) for p in (ROOT / "data-raw" / "vitaldb" / "ecg").glob("*.gz"))
    if a.split != "all":
        cases = [c for c in cases if (c % 5 == 0) == (a.split == "dev")]
    if a.limit:
        cases = cases[: a.limit]
    print(f"{len(cases)} cases with ECG", flush=True)
    rows, t_start = [], time.time()
    with ProcessPoolExecutor(a.workers) as ex:
        futs = {ex.submit(one, c, a.detector): c for c in cases}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                rows += f.result()
            except Exception as e:
                rows.append(dict(case=futs[f], status=f"error: {type(e).__name__}: {e}"[:150]))
            if i % 25 == 0:
                print(f"  {i}/{len(cases)} ({time.time() - t_start:.0f} s)", flush=True)
    df = pd.DataFrame(rows)
    (ROOT / "results" / "patient_level").mkdir(parents=True, exist_ok=True)
    df.drop(columns=["rr_err_abs_sum_samples"], errors="ignore").to_csv(ROOT / "results" / "patient_level" / f"detector_validation_cases_{a.detector}_{a.split}.csv", index=False)
    ok = df[df["status"] == "ok"]
    print("status:", df["status"].value_counts().to_dict())
    summ = summarise(ok, a.detector)
    (ROOT / "results" / "checks" / f"detector_validation_summary_{a.detector}_{a.split}.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summ.items() if k != "criteria"}, indent=1))
