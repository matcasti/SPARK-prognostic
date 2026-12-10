"""R-peak detection and RR extraction for the raw-ECG datasets (MUSIC, VitalDB, Barcelona, MOVER), and the matching used to validate the detector.

    python tools/data/beats.py selftest                        synthetic ECG with known R peaks (no data): detection, matching, RR extraction
    python tools/data/beats.py record <wfdb_record_path> <out.csv.gz> [--lead N] [--max-min M]   one WFDB record -> NN intervals (time, rri) + a QC line (JSON on stdout)

Design: xqrs detection (wfdb) on the best lead, peak position refined to the local maximum and then to sub-sample precision by a parabola
(matters at 128-200 Hz Holter rates), RR intervals, and an interval-based screen: an interval is NN when it is within `nn_tol` of the median of its neighbours (the usual 20% rule);
ectopy/artefact is therefore only a proxy here, the rhythm decision rule is validated on the VitalDB Arrhythmia annotations before any outcome is opened. The output has no outcome information.
"""
import argparse, json, sys
import numpy as np

RR_RANGE = (0.25, 2.5)  # s, as config.R cfg$io$rr_range_s


def detect_rpeaks(sig, fs):
    """R-peak times (s) in one ECG channel (1-D array)."""
    import wfdb.processing as wp
    sig = np.asarray(sig, dtype=float)
    sig = sig - np.nanmedian(sig)
    sig = np.nan_to_num(sig)
    peaks = np.asarray(wp.xqrs_detect(sig=sig, fs=fs, verbose=False), dtype=int)
    if peaks.size == 0:
        return np.array([])
    peaks = np.asarray(wp.correct_peaks(sig, peaks, search_radius=max(1, int(0.05 * fs)), smooth_window_size=max(1, int(0.02 * fs)), peak_dir="up"), dtype=int)
    peaks = np.unique(peaks[(peaks > 0) & (peaks < len(sig) - 1)])
    # parabolic refinement of the maximum (sub-sample precision)
    y0, y1, y2 = sig[peaks - 1], sig[peaks], sig[peaks + 1]
    denom = y0 - 2 * y1 + y2
    shift = np.where(np.abs(denom) > 1e-12, 0.5 * (y0 - y2) / denom, 0.0)
    return (peaks + np.clip(shift, -0.5, 0.5)) / fs


def detect_rpeaks_fast(sig, fs):
    """Vectorised QRS detector for 24-h recordings (xqrs needs about 30 minutes per lead-day): band-pass 5-18 Hz, squared derivative, 120-ms moving integration, threshold at 25% of the local
    98th percentile of the envelope (8-s blocks and their neighbours), peaks at least 250 ms apart, each moved to the extremum of the band-passed signal within +-80 ms and refined by a parabola.
    About 1-2 s per hour of ECG. Its agreement with xqrs and with expert annotations is checked in validate_beats.py."""
    from scipy.signal import butter, sosfiltfilt, find_peaks
    x = np.nan_to_num(np.asarray(sig, dtype=float))
    x = x - np.median(x)
    sos = butter(2, [5 / (fs / 2), min(18.0, fs / 2 - 1) / (fs / 2)], btype="band", output="sos")
    xf = sosfiltfilt(sos, x)
    d = np.gradient(xf)
    e = d * d
    w = max(1, int(0.12 * fs))
    env = np.convolve(e, np.ones(w) / w, mode="same")
    B = int(8 * fs)
    nb = len(env) // B + 1
    p98 = np.array([np.percentile(env[max(0, (i - 1) * B):(i + 2) * B], 98) if len(env[max(0, (i - 1) * B):(i + 2) * B]) else 0.0 for i in range(nb)])
    thr = 0.25 * p98[np.minimum(np.arange(len(env)) // B, nb - 1)]
    pk, _ = find_peaks(env, height=thr, distance=max(1, int(0.25 * fs)))
    if pk.size == 0:
        return np.array([])
    h = int(0.08 * fs)
    idx = np.clip(pk[:, None] + np.arange(-h, h + 1)[None, :], 0, len(xf) - 1)
    loc = idx[np.arange(len(pk)), np.argmax(np.abs(xf[idx]), axis=1)]
    loc = np.unique(loc[(loc > 0) & (loc < len(xf) - 1)])
    a = np.abs(xf)
    y0, y1, y2 = a[loc - 1], a[loc], a[loc + 1]
    den = y0 - 2 * y1 + y2
    shift = np.where(np.abs(den) > 1e-12, 0.5 * (y0 - y2) / den, 0.0)
    return (loc + np.clip(shift, -0.5, 0.5)) / fs


def match_peaks(ref, det, tol_s=0.15):
    """Greedy one-to-one matching of detected to reference peaks within `tol_s`. Returns dict(tp, fp, fn, sensitivity, ppv, err_ms) with err_ms the signed errors of the matched pairs."""
    ref, det = np.sort(np.asarray(ref, float)), np.sort(np.asarray(det, float))
    used = np.zeros(len(det), bool)
    err = []
    for r in ref:
        i = np.searchsorted(det, r)
        cand = [j for j in (i - 1, i) if 0 <= j < len(det) and not used[j] and abs(det[j] - r) <= tol_s]
        if cand:
            j = min(cand, key=lambda j: abs(det[j] - r))
            used[j] = True
            err.append((det[j] - r) * 1000)
    tp = len(err)
    fp, fn = int((~used).sum()), len(ref) - tp
    return dict(tp=tp, fp=fp, fn=fn, sensitivity=tp / max(1, len(ref)), ppv=tp / max(1, len(det)), err_ms=np.array(err))


def rr_nn(peaks_s, nn_tol=0.20, k=5, rr_range=RR_RANGE):
    """(time of the end of each interval, rri) for the intervals judged normal-to-normal; also returns a QC dict."""
    t = np.asarray(peaks_s, float)
    if t.size < 3:
        return np.array([]), np.array([]), dict(n_beats=int(t.size), n_nn=0, valid_frac=0.0, frac_flagged=np.nan, max_gap_s=np.nan, duration_h=0.0)
    rr = np.diff(t)
    ok = (rr >= rr_range[0]) & (rr <= rr_range[1])
    med = np.array([np.median(rr[max(0, i - k): i + k + 1]) for i in range(len(rr))])
    nn = ok & (np.abs(rr - med) <= nn_tol * med)
    tt, rrr = t[1:][nn], rr[nn]
    dur = t[-1] - t[0]
    qc = dict(n_beats=int(t.size), n_nn=int(nn.sum()), valid_frac=float(min(1.0, rrr.sum() / dur)) if dur > 0 else 0.0, frac_flagged=float(1 - nn.mean()),
              max_gap_s=float(np.diff(tt).max()) if tt.size > 1 else float("nan"), duration_h=float(dur / 3600))
    return tt - t[0], rrr, qc


def best_lead(sigs, fs, probe_s=600, detector=None):
    """Index of the channel whose first `probe_s` seconds give the most regular detection (share of intervals inside the RR range with small local deviation)."""
    scores = []
    for j in range(sigs.shape[1]):
        p = (detector or detect_rpeaks)(sigs[: int(probe_s * fs), j], fs)
        scores.append(rr_nn(p)[2]["valid_frac"] if p.size > 3 else 0.0)
    return int(np.argmax(scores))


def selftest():
    rng = np.random.default_rng(3)
    fs, dur = 200, 120
    rr = np.clip(0.85 + 0.05 * rng.standard_normal(200), 0.6, 1.2)
    truth = np.cumsum(rr)
    truth = truth[truth < dur - 1]
    n = fs * dur
    t = np.arange(n) / fs
    ecg = np.zeros(n)
    for r in truth:                                          # QRS-like biphasic complex plus a T wave
        ecg += 1.0 * np.exp(-((t - r) ** 2) / (2 * 0.010 ** 2)) - 0.15 * np.exp(-((t - r + 0.03) ** 2) / (2 * 0.012 ** 2)) + 0.25 * np.exp(-((t - r - 0.25) ** 2) / (2 * 0.04 ** 2))
    ecg += 0.03 * rng.standard_normal(n) + 0.1 * np.sin(2 * np.pi * 0.2 * t)
    det = detect_rpeaks(ecg, fs)
    m = match_peaks(truth, det)
    assert m["sensitivity"] > 0.97 and m["ppv"] > 0.97, m
    assert abs(np.median(m["err_ms"])) < 12 and np.percentile(np.abs(m["err_ms"]), 95) < 20, (np.median(m["err_ms"]), np.percentile(np.abs(m["err_ms"]), 95))
    tt, rrr, qc = rr_nn(det)
    assert qc["valid_frac"] > 0.9 and abs(np.median(rrr) - np.median(rr)) < 0.02, qc
    p2 = np.insert(truth, 5, truth[4] + 0.3)                  # an ectopic-like short interval is flagged, not kept as NN
    assert rr_nn(p2)[2]["frac_flagged"] > 0
    assert match_peaks([1, 2, 3], [1.01, 2.5])["tp"] == 1
    detf = detect_rpeaks_fast(ecg, fs)                                    # the fast detector on the same synthetic ECG
    mf = match_peaks(truth, detf)
    assert mf["sensitivity"] > 0.97 and mf["ppv"] > 0.97 and abs(np.median(mf["err_ms"])) < 12, mf
    print("selftest fast detector: sensitivity %.3f, PPV %.3f, median error %.1f ms" % (mf["sensitivity"], mf["ppv"], np.median(mf["err_ms"])))
    print("selftest ok: sensitivity %.3f, PPV %.3f, median error %.1f ms, 95th percentile |error| %.1f ms" % (m["sensitivity"], m["ppv"], np.median(m["err_ms"]), np.percentile(np.abs(m["err_ms"]), 95)))


def record(path, out, lead=None, max_min=None):
    import wfdb, pandas as pd
    r = wfdb.rdrecord(path, sampto=int(max_min * 60 * 200) if max_min else None)
    sig, fs = r.p_signal, r.fs
    j = lead if lead is not None else best_lead(sig, fs)
    peaks = detect_rpeaks(sig[:, j], fs)
    tt, rrr, qc = rr_nn(peaks)
    pd.DataFrame({"time": tt, "rri": rrr}).to_csv(out, index=False, float_format="%.5f", compression="gzip")
    qc.update(fs=float(fs), lead=int(j), n_leads=int(sig.shape[1]), record=str(path))
    print(json.dumps(qc))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["selftest", "record"])
    ap.add_argument("path", nargs="?")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--lead", type=int)
    ap.add_argument("--max-min", type=float)
    a = ap.parse_args()
    if a.cmd == "selftest":
        selftest()
    else:
        record(a.path, a.out, a.lead, a.max_min)
