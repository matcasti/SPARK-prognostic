# SPARK as a prognostic instrument from RR intervals alone

Code, aggregate results and manuscript of a study of **SPARK** (a stochastic two-drive state-space model of RR intervals; frozen release v1.0.0, in `vendor/spark/`) as a clinical prognostic instrument, in **open or registered-access data**: 24-hour Holter recordings from heart failure (MUSIC) and from patients referred to cardiology (UVA), and intraoperative electrocardiography from surgery in Korea (VitalDB) and the United States (MOVER, available after registration and a data use agreement). Open intensive-care waveforms (Barcelona surgical ICU) and a drug sub-study (CAST RR) are used for feasibility, reliability and responsiveness only, because no open dataset links ICU electrocardiography to outcomes.

Every SPARK element is evaluated against a clinical baseline and conventional heart-rate variability (HRV): parameters, latent-state summaries, and STATE descriptors of the response to a perturbation. All results are reported with the same weight; none was selected after the fact.

## Main results

| Question | Result |
|---|---|
| Is SPARK a measurement? | Split-half reliability of the two amplitudes 0.89 and 0.90 (UVA; 5 of 8 block features reliable, 3 of 8 (VitalDB) and 4 of 8 (MOVER) in two hours of surgery); partial correlation with age -0.67 against -0.31 for RMSSD; class I antiarrhythmic drugs lower log SD_p by 0.57 SD (RMSSD by 0.02); 1.1 CPU-minutes per 24-hour recording |
| Are lower amplitudes riskier everywhere? | Odds ratio for halving SD_p, adjusted for age and sex: 2.3 (MUSIC), 1.7 (UVA), 2.0 (VitalDB), 1.4 (MOVER), pooled 1.77 (95% CI 1.19 to 2.62; same direction, different size, I^2 93%); unchanged when heart rate is added (2.4, 1.7, 2.2, 1.3), whereas RMSSD loses most of its association (1.1, 0.9, 1.1, 1.1) and SDNN is attenuated; pooled per SD with heart rate: SD_p 1.59, SDNN 1.60, RMSSD 1.06 |
| Does a simple score travel? | Age + sex + the two amplitudes, frozen and applied to the other cohort of its setting: UVA 0.798 vs 0.747 for age and sex; MUSIC 0.733 vs 0.665; MOVER 0.582 vs 0.521; VitalDB 0.673 vs 0.641; absolute risk does not travel |
| What does SPARK predict by itself? | AUROC 0.675, 0.777, 0.747, 0.617 against 0.666, 0.747, 0.737, 0.657 for nine HRV indices (slightly higher in MUSIC, UVA and VitalDB with intervals that include 0, lower in MOVER; pooled difference -0.002, 95% CI -0.051 to 0.048) |
| Where does SPARK add? | Two amplitudes over age and sex: +0.059, +0.036, +0.042, +0.073 (all intervals above 0; pooled +0.053, prediction interval -0.027 to 0.133); SPARK over HRV: +0.050 (VitalDB), +0.022 (UVA, interval includes 0), +0.006 (MOVER), +0.008 (MUSIC) |
| Does it add to a clinical baseline with HRV? | No: MUSIC -0.006, UVA (frozen) -0.002, VitalDB +0.002, MOVER -0.0002; pooled over the four +0.0003 (95% CI -0.002 to 0.003; REML with the Hartung-Knapp-Sidik-Jonkman interval) |
| Beyond death? | Odds ratio for halving SD_p 1.4 to 2.1 for five VitalDB complications; pump-failure death 3.0, not sudden death (1.2), in MUSIC; MOVER long stay: +0.080 over age and sex |
| Response to the incision (STATE)? | Associated with the outcome independently of the resting amplitudes; no measurable gain in AUROC |
| Does the model fit the series? | It removes most serial dependence of the series, but the innovations are not white and have heavy tails in surgery |
| Who was analysed? | The cohort rules kept 54% (MUSIC), 72% (UVA), 65% (VitalDB), 64% (MOVER); those left out were older and had higher outcome rates |

The numbers come from `results/`; the text of the manuscript is generated from them (`R/report/`), so no figure in it is typed by hand.

## What is in this repository

```
README.md, config.R, pipeline.R   this file; every setting; every step with what it reads and writes
vendor/spark/        the frozen SPARK release (v1.0.0), md5-pinned, never edited here
R/                   functions by layer: core, io (one adapter per dataset), signals, features, models, report
analysis/            one script per step: datasets/ (01-02), features/ (03-08), models/ (09-11, 20, 22-30), validation/ (12-17), outputs/ (18 figures, 19 summary, 21 export)
tools/               run_all.R (the runner); data/ (download, preparation of RR series, beat detection, rhythm screen, data manifest); checks/ (environment, detector validation, ectopy calibration)
tests/               structure, leakage guards, metrics, folds, a SPARK fit on synthetic data
manuscript/          manuscript.qmd, supplementary.qmd, figures/, support/ (bibliography, style), render/ (HTML and PDF)
results/             SUMMARY.md, aggregate/ (every aggregate table as CSV), checks/ (validation summaries)
data-raw/, data/     not in the repository: see data-raw/README.md
```

Patient-level data are **not** included, and neither are the intermediate `results/*.rds` (they contain per-patient rows). What is published is code, the aggregate tables that the manuscript is built from (`results/aggregate/`, one CSV per table) and the rendered manuscript and supplement.

## Reproducing the analysis

Requirements: R 4.5 with the packages checked by `tools/checks/check_env.R`, a C++ compiler (the SPARK filter), Python 3 with `numpy`, `pandas`, `scikit-learn`, `wfdb` and `vitaldb`, and Quarto for the manuscript.

```bash
make env                                    # packages, compiler, Python, Quarto
make test-quick                             # structure and unit tests, seconds
Rscript tools/data/download.R list          # the open datasets and their sizes (nothing is downloaded without --yes)
make list                                   # the steps, what each reads and writes
make run                                    # everything that is missing, then the manuscript (resumable)
make status                                 # missing / stale / fresh, per dataset
make submission                             # manuscript (docx, PDF), supplement and figures in manuscript/submission/
Rscript tools/run_all.R --redo=09 --cores=6 # recompute one step
```
The raw data must be obtained by each user under the terms of the datasets (`data-raw/README.md`; MOVER after registration with its hosts); `tools/data/data_manifest.json` lists exactly which files were used. Fitting SPARK to every 24-hour recording is the long part (hours on 8 cores); the runner never recomputes what already exists.

## The workflow in one picture

```
raw data (data-raw/)  ->  P1-P8 prepare: RR series per recording (data/)
  ->  01-02 cohorts and quality  ->  03-06 SPARK fits, HRV, SPARK and STATE features  ->  08 analysis tables
  ->  09-11 models, 20 SPARK alone and combined, 22-30 two-number summary, values in bpm, complications, transport, model adequacy, response to the surgical incision, sampling rate, pooling over the cohorts
  ->  12-17 validation (instrument, increments, subgroups, robustness, controls, feasibility)
  ->  18 figures, 19 summary, 21 aggregate tables  ->  quarto render: manuscript and supplement
```

## Feature groups

| Group | Content |
|---|---|
| G0 | clinical baseline available in each dataset (age, sex and the dataset's own clinical variables, fixed before any outcome was examined) |
| G1 | conventional HRV from the same cleaned RR series: heart rate, SDNN, RMSSD, pNN50, LF, HF, LF/HF, DFA alpha 1, sample entropy |
| G2 | SPARK parameters per 10-minute block: amplitudes of the two drives (SD_p, SD_s, in bpm), time constants, summarised across blocks |
| G3 | SPARK latent-state summaries: trend and variability of the amplitudes, state correlation, posterior uncertainty, circadian features in 24-hour recordings |
| G4 | STATE descriptors of the response to a perturbation with known timing (surgical incision and emergence in VitalDB): maximum distance from the resting region, recovery time, probability of return |

The configuration of each group is in `config.R`; the definitions are in the manuscript and its supplement.

## Licence and citation

Code: MIT (`LICENSE`). The frozen SPARK release keeps its own licence (`vendor/spark/LICENSE`). Datasets keep their own licences and must be cited as stated in `data-raw/README.md`. Citation metadata: `CITATION.cff` (authors, title and version provisional until the paper is published).
