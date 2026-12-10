"""MOVER EPIC tables (data-raw/mover/EPIC_EMR.tar.gz, EPIC_MRN_PAT_ID.csv) -> data/mover/clinical.csv: one row per surgery (LOG_ID) with the clinical baseline and the outcomes.

    python -I tools/data/prep_mover_clinical.py

Read from the archive without extracting it. Patient-level output in the git-ignored data store; prints aggregates only.
Baseline (known at the end of anaesthesia; twelve candidates as in VitalDB): age (BIRTH_DATE holds the age in years, capped at 90 by the de-identification), sex, BMI (height in feet and
inches, weight in ounces), ASA class, inpatient (not outpatient surgery), general anaesthesia, anaesthesia duration, hypertension and diabetes (in the patient's history, which is coded in
ICD-9-CM: hypertensive disease 401-405 and diabetes 249-250; ICD-10 I10-I16 and E08-E13 are also accepted; that table has no dates, a limitation), and the last creatinine, haemoglobin and albumin in the 30 days before entering the operating room.
Outcomes (after the end of anaesthesia): death in hospital (discharge disposition "Expired"); the ICU admission flag of the encounter (its timing is not given); the composite of the two
(as VitalDB: death or intensive care); postoperative stay of 14 days or more (discharge minus leaving the operating room) among those discharged alive; acute kidney injury by the KDIGO
creatinine criteria (a rise of 0.3 mg/dL within 48 h or 1.5 times the baseline within 7 days after the end of anaesthesia; baseline = the pre-operative creatinine, below 4 mg/dL).
"""
import re, sys, tarfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW, OUT = ROOT / "data-raw" / "mover", ROOT / "data" / "mover"
FMT = "%m/%d/%y %H:%M"


def member(t, name):
    for m in t:
        if m.name.endswith(name):
            return m


def main():
    with tarfile.open(RAW / "EPIC_EMR.tar.gz", "r:gz") as t:
        info = pd.read_csv(t.extractfile(member(t, "patient_information.csv")), dtype=str)
    with tarfile.open(RAW / "EPIC_EMR.tar.gz", "r:gz") as t:      # second pass: labs (a large table, read in chunks) and the history
        m = member(t, "patient_labs.csv")
        keep = []
        for ch in pd.read_csv(t.extractfile(m), dtype=str, usecols=["LOG_ID", "MRN", "Lab Name", "Observation Value", "Collection Datetime"], chunksize=2_000_000):
            keep.append(ch[ch["Lab Name"].isin(["Creatinine", "Hemoglobin", "Albumin"])])
        labs = pd.concat(keep)
        hist = pd.read_csv(t.extractfile(member(t, "patient_history.csv")), dtype=str)
    xw = pd.read_csv(RAW / "EPIC_MRN_PAT_ID.csv", dtype=str).drop_duplicates("LOG_ID")

    d = info.drop_duplicates("LOG_ID").copy()
    for c in ("HOSP_DISCH_TIME", "IN_OR_DTTM", "OUT_OR_DTTM", "AN_START_DATETIME", "AN_STOP_DATETIME"):
        d[c] = pd.to_datetime(d[c], format=FMT, errors="coerce")
    d["age"] = pd.to_numeric(d["BIRTH_DATE"], errors="coerce")
    d["sex_m"] = np.where(d["SEX"] == "Male", 1, np.where(d["SEX"] == "Female", 0, np.nan))
    hm = d["HEIGHT"].str.extract(r"(\d+)'\s*([\d.]+)").astype(float)
    h_m = (hm[0] * 12 + hm[1]) * 0.0254
    w_kg = pd.to_numeric(d["WEIGHT"], errors="coerce") * 0.0283495
    d["bmi"] = (w_kg / h_m ** 2).where(lambda b: (b > 10) & (b < 80))
    d["asa"] = pd.to_numeric(d["ASA_RATING_C"], errors="coerce").where(lambda a: a <= 5)
    d["inpatient"] = (d["PATIENT_CLASS_GROUP"] == "Inpatient").astype(float)
    d["general"] = d["PRIMARY_ANES_TYPE_NM"].fillna("").str.startswith("General").astype(float)
    d["ane_duration_h"] = (d["AN_STOP_DATETIME"] - d["AN_START_DATETIME"]).dt.total_seconds() / 3600
    codes = hist.assign(code=hist["diagnosis_code"].fillna("").str.upper().str.replace(".", "", regex=False))
    # the history is coded in ICD-9-CM (401.9, 250.00); matching ICD-10 alone found no patient. Both are accepted: ICD-9 401-405 / 249-250, ICD-10 I10-I16 / E08-E13
    htn = set(codes.loc[codes["code"].str.match(r"^(40[1-5]|I1[0-6])"), "mrn"]); dm = set(codes.loc[codes["code"].str.match(r"^(249|250|E0[89]|E1[0-3])"), "mrn"])
    has_hist = set(codes["mrn"])
    d["preop_htn"] = np.where(d["MRN"].isin(has_hist), d["MRN"].isin(htn).astype(float), np.nan)
    d["preop_dm"] = np.where(d["MRN"].isin(has_hist), d["MRN"].isin(dm).astype(float), np.nan)

    labs["v"] = pd.to_numeric(labs["Observation Value"].str.replace(r"[<>]", "", regex=True), errors="coerce")
    labs["ts"] = pd.to_datetime(labs["Collection Datetime"], errors="coerce", format="mixed")
    print(f"lab rows kept {len(labs):,}; unparsed values {labs['v'].isna().mean():.3f}; unparsed times {labs['ts'].isna().mean():.3f}")
    labs = labs.dropna(subset=["v", "ts"])
    lt = labs.merge(d[["LOG_ID", "MRN", "IN_OR_DTTM", "AN_STOP_DATETIME"]], on="MRN", suffixes=("_lab", ""))       # by patient, so tests of another encounter in the 30 days count as pre-operative
    pre = lt[(lt["ts"] < lt["IN_OR_DTTM"]) & (lt["ts"] >= lt["IN_OR_DTTM"] - pd.Timedelta(days=30))].sort_values("ts")
    last = pre.groupby(["LOG_ID", "Lab Name"])["v"].last().unstack()
    for nm, col in (("Creatinine", "preop_cr"), ("Hemoglobin", "preop_hb"), ("Albumin", "preop_alb")):
        d[col] = d["LOG_ID"].map(last[nm]) if nm in last else np.nan
    post = lt[(lt["Lab Name"] == "Creatinine") & (lt["ts"] > lt["AN_STOP_DATETIME"]) & (lt["ts"] <= lt["AN_STOP_DATETIME"] + pd.Timedelta(days=7))].copy()
    post["h"] = (post["ts"] - post["AN_STOP_DATETIME"]).dt.total_seconds() / 3600
    m48 = post[post["h"] <= 48].groupby("LOG_ID")["v"].max(); m7 = post.groupby("LOG_ID")["v"].max()
    b = d["preop_cr"]; a48 = d["LOG_ID"].map(m48); a7 = d["LOG_ID"].map(m7)
    d["aki"] = np.where(b.isna() | (b >= 4) | a7.isna(), np.nan, (((a48 - b) >= 0.3) | (a7 >= 1.5 * b)).astype(float))

    d["death_inhosp"] = (d["DISCH_DISP"] == "Expired").astype(float)
    d["icu_flag"] = np.where(d["ICU_ADMIN_FLAG"].isin(["Yes", "No"]), (d["ICU_ADMIN_FLAG"] == "Yes").astype(float), np.nan)
    d["death_or_icu"] = np.where(d["icu_flag"].isna(), np.nan, ((d["death_inhosp"] == 1) | (d["icu_flag"] == 1)).astype(float))
    d["postop_stay_d"] = (d["HOSP_DISCH_TIME"] - d["OUT_OR_DTTM"]).dt.total_seconds() / 86400
    d["stay14"] = np.where(d["postop_stay_d"].isna() | (d["death_inhosp"] == 1), np.nan, (d["postop_stay_d"] >= 14).astype(float))
    d = d.merge(xw[["LOG_ID", "PAT_ID"]], on="LOG_ID", how="left")
    cols = ["LOG_ID", "PAT_ID", "AN_STOP_DATETIME", "age", "sex_m", "bmi", "asa", "inpatient", "general", "ane_duration_h", "preop_htn", "preop_dm", "preop_cr", "preop_hb", "preop_alb",
            "death_inhosp", "icu_flag", "death_or_icu", "postop_stay_d", "stay14", "aki"]
    OUT.mkdir(parents=True, exist_ok=True)
    d[cols].to_csv(OUT / "clinical.csv", index=False)
    n = len(d)
    print(f"surgeries {n:,}; patients (PAT_ID) {d['PAT_ID'].nunique():,}; without PAT_ID {d['PAT_ID'].isna().sum()}")
    print("missing share:", {c: round(float(d[c].isna().mean()), 3) for c in cols[3:15]})
    print("outcomes (events / evaluable):", {c: f"{int(np.nansum(d[c]))}/{int(d[c].notna().sum())}" for c in ("death_inhosp", "icu_flag", "death_or_icu", "stay14", "aki")})


if __name__ == "__main__":
    main()
