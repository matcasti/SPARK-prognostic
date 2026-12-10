# data-raw/ and data/

Neither folder is part of the repository: patient-level data are never published here, and each dataset is obtained by the user under its own terms. `data-raw/<dataset>/` holds the raw files, `data/<dataset>/` the RR series prepared from them (`tools/data/prepare.R`, `tools/data/prep_*.py`; steps P1-P6 of `pipeline.R`). `tools/data/data_manifest.json` lists the files used, in download batches, and `tools/data/fetch.py` downloads a batch (`python -I tools/data/fetch.py list`; `get --batch N --yes`). Checksums of the files that were used are in `SHA256SUMS.txt`.

The datasets are open, except MOVER, which its hosts release after registration and a data use agreement; its files are downloaded by the registered user and prepared with `tools/data/prep_mover.py` and `tools/data/prep_mover_clinical.py`. No credentialed dataset (for example MIMIC) is used.

| Dataset | Population and signals | Outcomes | Role here | Licence |
|---|---|---|---|---|
| MUSIC (PhysioNet 1.0.1, doi 10.13026/z3m7-rf58) | ambulatory chronic heart failure, 8 Spanish hospitals; 936 24-hour Holter recordings (200 Hz, WFDB), no beat annotations (own QRS detection) | all-cause, sudden and pump-failure death over about 44 months | derivation cohort | Open Database License 1.0 |
| UVA Holter Beat Annotation Files v3.0 (doi 10.18130/V3/TSJ8IC) | patients referred to cardiology, University of Virginia 2005-2010; 24-hour Holter beat annotations | death and follow-up (first recording per patient) | external validation | CC0 1.0 |
| VitalDB (PhysioNet 1.0.0, doi 10.13026/czw8-9p62) | 6,388 non-cardiac surgical cases, Seoul; ECG at 500 Hz, timed events, laboratory results | in-hospital death, postoperative complications, response to incision | new setting; the only set with timed perturbations | CC BY 4.0 on PhysioNet; the data use agreement of vitaldb.net (CC BY-NC-SA 4.0, research use, no re-distribution of raw data) applies |
| VitalDB Arrhythmia Database (doi 10.13026/axd6-wm13) | expert R-peak, beat-class and rhythm annotations of 482 cases | none | validation of the beat detector and of the rhythm screen | CC BY 4.0 |
| MOVER (Medical Informatics Operating Room Vitals and Events Repository, University of California Irvine, doi 10.24432/C5VS5G; Samad et al., JAMIA Open 2023, doi 10.1093/jamiaopen/ooad084) | adult surgery at an academic hospital in the United States; operating-room waveforms (ECG at 120 Hz) and the electronic record of each encounter (EPIC archives) | in-hospital death, intensive-care stay, hospital stay, acute kidney injury | second perioperative cohort | data use agreement of the hosts (registered access, no re-distribution, no re-identification) |
| Barcelona surgical-ICU continuous signals (PhysioNet 1.0.0) | 4,349 recordings, ECG at 500 Hz | none | ICU feasibility, quality, reliability, runtime | CC BY 4.0 |
| CAST RR Interval Sub-Study (PhysioNet) | 24-hour RR series, baseline and on-drug records | none in the download | responsiveness of the SPARK amplitudes to class I antiarrhythmic drugs | Open Data Commons Attribution 1.0 |

Notes
- The Holter recordings are used for the first recording of each adult patient only; the rules of the cohorts are in `R/io/cohorts.R` and `config.R` and were fixed before outcomes were examined.
- Derived patient-level features are not redistributed. The aggregate tables behind every number of the manuscript are in `results/aggregate/`.
- The aggregate tables hold counts of patients, events and exclusion reasons, performance estimates and coefficients; they contain no individual rows or identifiers.
- Cite each dataset as its page requests; the VitalDB data use agreement also asks for an acknowledgement of the provider's funders.
