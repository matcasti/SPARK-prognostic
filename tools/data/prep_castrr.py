"""CAST RR Interval Sub-Study (PhysioNet crisdb): beat annotations of 24-h Holter recordings of post-infarction patients, one baseline record (suffix a, no drug) and one on-drug record (suffix b) per patient;
folders e (encainide), f (flecainide), m (moricizine). Used for RESPONSIVENESS only: outcomes are not in the download.

    python -I tools/data/prep_castrr.py [--workers 4] [--limit N] [--merge]

Per record: the annotated beats (N normal; V, A and other labels ectopic; Q unclassifiable; | artefact) -> normal-to-normal intervals (both beats N, consecutive, 0.25-2.5 s) exactly as the UVA adapter; data/castrr/<record>.csv with
time (s from the first beat) and rri; QC fields as UVA (n_beats, duration_h, frac_ectopic from the labels, valid_frac, max_gap_s) plus pair (patient id), drug (folder), medication and age range from the header comments and the clock start of the first beat.
"""
import argparse, json, re, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data-raw" / "castrr"
OUT = ROOT / "data" / "castrr"
EXCLUDED = {"|", "~", "+", '"', "x", "!"}                     # artefact or non-beat marks


def one(rec):
    import numpy as np, pandas as pd, wfdb
    rid = Path(rec).name
    qc_file = OUT / "qc" / f"{rid}.json"
    if qc_file.exists():
        return rid, "skipped"
    qc = dict(record=rid, drug={"e": "encainide", "f": "flecainide", "m": "moricizine"}[rid[0]], period="baseline" if rid.endswith("a") else "on_drug", pair=rid[:-1])   # `pair`, not `patient`: the cohort table has its own patient column
    try:
        h = wfdb.rdheader(str(RAW / rec))
        for c in h.comments:
            m = re.search(r"First beat=(\d+):(\d+):(\d+)", c)
            if m:
                qc["clock_start_h"] = int(m.group(1)) + int(m.group(2)) / 60 + int(m.group(3)) / 3600
            m = re.search(r"<age-range>: ([^,]+), <sex>: (\w+), <medication>: (\w+)", c)
            if m:
                qc.update(age_range=m.group(1), sex=m.group(2), medication=m.group(3))
        a = wfdb.rdann(str(RAW / rec), "atr")
        sym = np.array(a.symbol)
        t = a.sample / float(a.fs)
        keep = ~np.isin(sym, list(EXCLUDED))
        t, sym = t[keep], sym[keep]
        n = len(t)
        if n < 100:
            qc.update(status="too few beats")
        else:
            rr = np.diff(t)
            normal = sym == "N"
            nn = normal[1:] & normal[:-1] & (rr >= 0.25) & (rr <= 2.5)
            tt, rrr = t[1:][nn] - t[0], rr[nn]
            dur = t[-1] - t[0]
            OUT.mkdir(parents=True, exist_ok=True)
            pd.DataFrame({"time": tt, "rri": rrr}).to_csv(OUT / f"{rid}.csv", index=False, float_format="%.4f")
            qc.update(status="ok" if len(rrr) >= 60 else "too few NN intervals", n_beats=int(n), duration_h=float(dur / 3600), frac_normal=float(normal.mean()), frac_ectopic=float(np.mean(~normal & (sym != "Q"))),
                      frac_unclassified=float(np.mean(sym == "Q")), n_nn=int(len(rrr)), valid_frac=float(min(1.0, rrr.sum() / dur)) if dur > 0 else 0.0, max_gap_s=float(np.diff(tt).max()) if len(tt) > 1 else None)
    except Exception as e:
        qc.update(status=f"error: {type(e).__name__}: {e}"[:200])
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
    print(f"{len(df)} records; status:", df["status"].value_counts().to_dict())
    ok = df[df["status"] == "ok"]
    if len(ok):
        print("by drug and period:", ok.groupby(["drug", "period"]).size().to_dict())
        print("duration (h) median:", round(ok["duration_h"].median(), 2), "| valid share median/10th pct:", round(ok["valid_frac"].median(), 3), round(ok["valid_frac"].quantile(0.1), 3), "| ectopic share median/90th pct:", round(ok["frac_ectopic"].median(), 4), round(ok["frac_ectopic"].quantile(0.9), 4))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit", type=int)
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.merge:
        merge()
        sys.exit(0)
    recs = sorted(p.relative_to(RAW).with_suffix("").as_posix() for d in ("e", "f", "m") for p in (RAW / d).glob("*.hea") if re.fullmatch(r"[efm]\d+[ab]", p.stem))
    todo = [r for r in recs if not (OUT / "qc" / f"{Path(r).name}.json").exists()]
    if a.limit:
        todo = todo[: a.limit]
    print(f"{len(recs)} records, {len(todo)} to process", flush=True)
    n = 0
    with ProcessPoolExecutor(a.workers) as ex:
        for f in as_completed([ex.submit(one, r) for r in todo]):
            rid, st = f.result()
            n += 1
            if n % 200 == 0 or st.startswith("error"):
                print(f"  {n}/{len(todo)} {rid} {st}", flush=True)
    merge()
