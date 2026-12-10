"""Rhythm screen for atrial fibrillation / flutter from RR intervals alone ("an automatic detector validated on the VitalDB Arrhythmia annotations before outcomes are opened").

    python -I tools/data/af_screen.py validate        fit on the development split, judge on the held-out cases, write results/checks/af_screen_summary.json and tools/data/af_screen_model.json
    python -I tools/data/af_screen.py selftest        synthetic regular / irregular series

Windows of 60 s (hop 30 s) of the annotated beats of each VitalDB Arrhythmia case (R-peak times and the rhythm label of each beat; only RR intervals enter the features, so the screen is usable on any RR series):
normalised RMSSD, coefficient of variation, sample entropy (m = 2, r = 0.2 SD), turning-point ratio and the share of successive differences above 50 ms. A window is AF when >= 80% of its beats are labelled AFIB/AFL and not-AF when <= 20%;
windows with more than 20% bad-quality beats or fewer than 30 beats are ignored. A logistic regression on the development fifth (case id divisible by 5) gives the window score; the probability threshold maximises balanced
accuracy there. Judged on the other four fifths, once: window AUROC, and at recording level the AF burden (share of windows flagged) against the annotated burden, with the rule "excluded when the burden exceeds 5%".
Acceptance fixed before the run: window AUROC >= 0.95 and recording-level sensitivity and specificity >= 0.90 for annotated burden > 5%.
"""
import json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
FEATS = ["nrmssd", "cv", "sampen", "tpr", "pnn50"]
ACCEPT = dict(window_auroc=0.95, recording_sens=0.90, recording_spec=0.90)
BURDEN_CUT = 0.05


def sampen(x, m=2, r_sd=0.2):
    x = np.asarray(x, float); n = len(x); r = r_sd * x.std()
    if n < 12 or r <= 0:
        return np.nan
    def cnt(mm):
        e = np.lib.stride_tricks.sliding_window_view(x, mm)[: n - m]
        d = np.max(np.abs(e[:, None, :] - e[None, :, :]), axis=2)
        return (np.sum(d <= r) - len(e)) / 2
    b, a = cnt(m), cnt(m + 1)
    return -np.log(a / b) if a > 0 and b > 0 else np.nan


def window_features(rr):
    """Features of one RR series (s) of a window; NaN when it is too short."""
    rr = np.asarray(rr, float)
    if len(rr) < 25:
        return None
    d = np.diff(rr)
    mean = rr.mean()
    tp = np.sum((rr[1:-1] > rr[:-2]) & (rr[1:-1] > rr[2:]) | (rr[1:-1] < rr[:-2]) & (rr[1:-1] < rr[2:])) / (len(rr) - 2)
    return dict(nrmssd=np.sqrt(np.mean(d ** 2)) / mean, cv=rr.std() / mean, sampen=sampen(rr), tpr=tp, pnn50=float(np.mean(np.abs(d) > 0.05)))


def rr_windows(times, labels, bad, win=60.0, hop=30.0):
    """Yield (features, af_fraction) for windows of an annotated beat series; RR intervals only between consecutive annotated beats less than 3 s apart."""
    out = []
    t0, t1 = times[0], times[-1]
    for s in np.arange(t0, t1 - win + 1e-9, hop):
        m = (times >= s) & (times < s + win)
        if m.sum() < 30 or bad[m].mean() > 0.2:
            continue
        tt = times[m]
        rr = np.diff(tt)
        if (rr > 3.0).any() or (rr < 0.2).any():
            continue
        f = window_features(rr)
        if f is None or not np.isfinite(list(f.values())).all():
            continue
        out.append((f, float(np.mean(labels[m]))))
    return out


def load_cases(cases):
    import pandas as pd
    rows = []
    for c in cases:
        a = pd.read_csv(ROOT / "data-raw" / "vitaldb_arrhythmia" / "Annotation_Files" / f"Annotation_file_{c}.csv").sort_values("time_second")
        t = a["time_second"].to_numpy(float)
        af = a["rhythm_label"].isin(["AFIB/AFL", "Atrial Fibrillation"]).to_numpy(float)
        bad = a["bad_signal_quality"].astype(str).eq("True").to_numpy(float)
        for f, frac in rr_windows(t, af, bad):
            rows.append(dict(case=c, frac_af=frac, **f))
    import pandas as pd
    return pd.DataFrame(rows)


def standardise(df, mu=None, sd=None):
    X = df[FEATS].to_numpy(float)
    if mu is None:
        mu, sd = X.mean(0), X.std(0) + 1e-9
    return (X - mu) / sd, mu, sd


def validate():
    import pandas as pd
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    md = pd.read_csv(ROOT / "data-raw" / "vitaldb_arrhythmia" / "metadata.csv")
    cases = sorted(int(c) for c in md["case_id"])
    dev_cases, test_cases = [c for c in cases if c % 5 == 0], [c for c in cases if c % 5 != 0]
    dev, test = load_cases(dev_cases), load_cases(test_cases)
    for d in (dev, test):
        d.drop(d[(d.frac_af > 0.2) & (d.frac_af < 0.8)].index, inplace=True)  # windows that are neither AF nor not-AF are left out
        d["y"] = (d.frac_af >= 0.8).astype(int)
    Xd, mu, sd = standardise(dev)
    clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000).fit(Xd, dev["y"])
    p_dev = clf.predict_proba(Xd)[:, 1]
    best, thr = -1, 0.5
    for t in np.linspace(0.05, 0.95, 91):
        se, sp = np.mean(p_dev[dev.y == 1] >= t), np.mean(p_dev[dev.y == 0] < t)
        if (se + sp) / 2 > best:
            best, thr = (se + sp) / 2, float(t)
    Xt, _, _ = standardise(test, mu, sd)
    p = clf.predict_proba(Xt)[:, 1]
    test["flag"] = (p >= thr).astype(int)
    out = dict(features=FEATS, threshold=thr, burden_cut=BURDEN_CUT, accept=ACCEPT, dev=dict(windows=int(len(dev)), af_windows=int(dev.y.sum()), balanced_accuracy=best),
               test=dict(windows=int(len(test)), af_windows=int(test.y.sum()), cases=int(test.case.nunique()), auroc=float(roc_auc_score(test.y, p)), window_sensitivity=float(np.mean(test.flag[test.y == 1])),
                         window_specificity=float(np.mean(1 - test.flag[test.y == 0]))))
    rec = test.groupby("case").agg(true_burden=("y", "mean"), flagged=("flag", "mean"), n=("y", "size"))
    rec = rec[rec.n >= 5]
    pos, neg = rec.true_burden > BURDEN_CUT, rec.true_burden <= BURDEN_CUT
    out["test"]["recordings"] = dict(n=int(len(rec)), annotated_af_over_cut=int(pos.sum()), sensitivity=float(np.mean(rec.flagged[pos] > BURDEN_CUT)) if pos.any() else None,
                                      specificity=float(np.mean(rec.flagged[neg] <= BURDEN_CUT)) if neg.any() else None, burden_correlation=float(np.corrcoef(rec.true_burden, rec.flagged)[0, 1]))
    r = out["test"]["recordings"]
    out["accepted"] = bool(out["test"]["auroc"] >= ACCEPT["window_auroc"] and r["sensitivity"] is not None and r["sensitivity"] >= ACCEPT["recording_sens"] and r["specificity"] >= ACCEPT["recording_spec"])
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results" / "checks" / "af_screen_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    (ROOT / "tools" / "data" / "af_screen_model.json").write_text(json.dumps(dict(features=FEATS, mu=mu.tolist(), sd=sd.tolist(), coef=clf.coef_[0].tolist(), intercept=float(clf.intercept_[0]), threshold=thr, burden_cut=BURDEN_CUT), indent=2), encoding="utf-8")
    print(json.dumps(out, indent=1))


def score_windows(rr_series_list, model=None):
    """Probability of AF for each RR window (list of arrays of RR in s) with the stored model."""
    m = model or json.loads((ROOT / "tools" / "data" / "af_screen_model.json").read_text())
    mu, sd, coef = np.array(m["mu"]), np.array(m["sd"]), np.array(m["coef"])
    p = []
    for rr in rr_series_list:
        f = window_features(rr)
        if f is None or not np.isfinite(list(f.values())).all():
            p.append(np.nan)
            continue
        z = (np.array([f[k] for k in m["features"]]) - mu) / sd
        p.append(1 / (1 + np.exp(-(float(z @ coef) + m["intercept"]))))
    return np.array(p)


def selftest():
    rng = np.random.default_rng(1)
    reg = 0.85 + 0.02 * rng.standard_normal(70)
    irr = np.clip(0.7 + 0.2 * rng.standard_normal(70), 0.3, 1.5)
    fr, fi = window_features(reg), window_features(irr)
    assert fi["nrmssd"] > 3 * fr["nrmssd"] and fi["pnn50"] > 5 * fr["pnn50"], (fr, fi)
    print("selftest ok", {k: round(v, 3) for k, v in fr.items()}, {k: round(v, 3) for k, v in fi.items()})


if __name__ == "__main__":
    {"validate": validate, "selftest": selftest}[sys.argv[1] if len(sys.argv) > 1 else "selftest"]()
