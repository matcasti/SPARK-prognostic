"""Calibration of the flagged-interval share (the NN screen of beats.rr_nn: an interval deviating more than 20% from the median of its neighbours) against the annotated ectopic-beat share, on the expert annotations of the
VitalDB Arrhythmia Database. Needed because MUSIC has no beat annotations: its rule "no more than 5% ectopic beats" (config.R) is applied to the flagged-interval share, and one ectopic beat usually flags
more than one interval (the short coupling interval and the long compensatory pause).

    python -I tools/checks/ectopy_calibration.py

For every case the annotated R-peak times are cut into stretches without gaps above 3 s and without noise or bad-quality beats; the flagged-interval share is computed with beats.rr_nn on the annotated times (no detector involved) and
compared with the share of beats annotated supraventricular (S) or ventricular (V). Reported: the pooled ratio (flagged intervals per ectopic beat), the flagged-interval share at which the annotated ectopic share crosses 5%
(a logistic-free estimate: the median flagged share among cases with annotated ectopy between 4% and 6%), and the cases-level Spearman correlation. Writes results/checks/ectopy_calibration.json. Aggregates only.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "data"))
import beats

rows = []
for p in sorted((ROOT / "data-raw" / "vitaldb_arrhythmia" / "Annotation_Files").glob("Annotation_file_*.csv")):
    a = pd.read_csv(p).sort_values("time_second")
    a = a[~a["bad_signal_quality"].astype(str).eq("True") & a["beat_type"].isin(["N", "S", "V"]) & ~a["rhythm_label"].isin(["Noise", "AFIB/AFL", "Atrial Fibrillation"])]
    if len(a) < 300:
        continue
    t = a["time_second"].to_numpy(float)
    ect = a["beat_type"].isin(["S", "V"]).to_numpy()
    cut = np.flatnonzero(np.diff(t) > 3.0) + 1
    n_beats = ect_n = n_int = n_flag = 0
    for seg_t, seg_e in zip(np.split(t, cut), np.split(ect, cut)):
        if len(seg_t) < 30:
            continue
        _, _, q = beats.rr_nn(seg_t)
        n_beats += len(seg_t); ect_n += int(seg_e.sum()); n_int += len(seg_t) - 1; n_flag += q["frac_flagged"] * (len(seg_t) - 1)
    if n_beats >= 300:
        rows.append(dict(case=p.stem, beats=n_beats, ectopic_share=ect_n / n_beats, flagged_share=n_flag / n_int))
d = pd.DataFrame(rows)
mid = d[(d.ectopic_share >= 0.04) & (d.ectopic_share <= 0.06)]
hi = d[d.ectopic_share > 0.01]
out = dict(cases=int(len(d)), pooled_flagged_per_ectopic_beat=float(d.eval("flagged_share*beats").sum() / max(1, d.eval("ectopic_share*beats").sum())),
           median_flagged_share_at_annotated_ectopy_4_to_6_percent=float(mid.flagged_share.median()) if len(mid) else None, cases_at_4_to_6_percent=int(len(mid)),
           median_flagged_per_ectopic_among_cases_with_ectopy_over_1_percent=float((hi.flagged_share / hi.ectopic_share).median()) if len(hi) else None,
           spearman=float(d.ectopic_share.corr(d.flagged_share, method="spearman")), share_of_cases_flagged_over_5_percent=float((d.flagged_share > 0.05).mean()), share_of_cases_ectopy_over_5_percent=float((d.ectopic_share > 0.05).mean()))
(ROOT / "results" / "checks" / "ectopy_calibration.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print(json.dumps(out, indent=1))
