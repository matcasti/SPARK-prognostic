# Results summary (generated 2026-11-29 15:27)

## Pipeline status
- rr_qc: done
- fit_spark: done
- fit_spark_music: done
- feat_spark_music: done
- analysis_table: done
- prediction: done
- prediction_sens: done
- external: done
- dynamic: done
- incremental: done
- subgroups: done
- robustness: done
- instrument: done
- instrument_music: done
- responsiveness: done
- feasibility: done
- figure_info: done

## Cohorts
UVA: The UVA table lists 2,893 recordings of 2,566 patients; 2,135 were adults and their first recording was used. 2,124 recordings were readable, 1,911 had at least 80% of the interval series valid, 1,766 kept the ectopic share at or below 5%, 1,567 were free of atrial fibrillation or flutter, 1,553 of paced rhythm and 1,547 had their outcome after the end of the recording, so 1,547 adults were eligible. Of the 1,692 adults with an evaluable 3-year outcome (death within 3 years or follow-up of at least 3 years; 131 deaths before exclusions), 1,233 remained, with 70 deaths (5.7%).

MUSIC: The MUSIC table lists 992 patients, 935 adults with a Holter recording. 935 files were readable, 724 kept at least 80% of the interval series valid, 575 kept the share of flagged intervals (the proxy for the 5% ectopic-beat limit, calibrated on annotated beats) at or below 7%, 572 were free of atrial fibrillation, flutter or other non-sinus rhythm by the Holter variable, 502 of pacemaker rhythm, so 502 were eligible. The analysis set for the 3-year outcome has 491 patients with 87 deaths (17.7%).

## Primary analysis
In MUSIC (491 patients, 87 events within 3 years), the cross-validated AUROC of the clinical baseline with conventional HRV (P1) was 0.740 and of the model that adds the SPARK parameters and latent-state summaries (P3) 0.732; the paired difference was -0.006 (95% CI -0.021 to 0.008), an interval that excluded gains of 0.02 or more.

For P3 the calibration slope was 1.05 and the calibration intercept 0.00; the mean net benefit of P3 over P1 across risk thresholds of 0.5 to 2 times the prevalence was -0.0016, positive at 38% of the thresholds.

## Sensitivity set (block-level validity, more patients)
In MUSIC (sensitivity set) (635 patients, 118 events within 3 years), the cross-validated AUROC of the clinical baseline with conventional HRV (P1) was 0.730 and of the model that adds the SPARK parameters and latent-state summaries (P3) 0.717; the paired difference was -0.011 (95% CI -0.026 to 0.003), an interval that excluded gains of 0.02 or more.

## External validation
Applied unchanged to UVA (1,225 patients, 68 events; clinical variables shared with the derivation set: age and sex), the frozen models had an AUROC of 0.804 (P1) and 0.802 (P3); the paired difference was -0.002 (95% CI -0.036 to 0.028). In VitalDB, where the outcome differs, the same model structure refitted by cross-validation (3,922 cases, 747 events of the composite perioperative outcome) gave a paired difference of 0.002 (95% CI -0.001 to 0.005). In MOVER, where the outcome differs, the same model structure refitted by cross-validation (6,320 cases, 2,346 events of the composite perioperative outcome) gave a paired difference of -0.000 (95% CI -0.001 to 0.001). Pooled over 3 validation sets (random effects) the difference was -0.000 (95% CI -0.001 to 0.001); 95% prediction interval -0.005 to 0.005.

## Pooled over the cohorts (step 30: REML, Hartung-Knapp-Sidik-Jonkman interval)
                                                what     k  estimate        lo
                                              <char> <int>     <num>     <num>
 1:                      OR halving rmssd | age, sex     4  1.290000  1.210000
 2:          OR halving rmssd | age, sex, heart rate     4  1.050000  0.978000
 3:                       OR halving sd_p | age, sex     4  1.770000  1.190000
 4:           OR halving sd_p | age, sex, heart rate     4  1.810000  1.160000
 5:                       OR halving sd_s | age, sex     4  1.640000  1.190000
 6:           OR halving sd_s | age, sex, heart rate     4  1.620000  1.160000
 7:                       OR halving sdnn | age, sex     4  2.200000  1.450000
 8:           OR halving sdnn | age, sex, heart rate     4  1.930000  1.160000
 9:             Age + sex -> Age + sex + two numbers     4  0.053100  0.020700
10:                         Age + sex -> Two numbers     4  0.038600 -0.018600
11: Age + sex + HRV -> Age + sex + HRV + two numbers     4  0.000428 -0.001000
12:               Clinical -> Clinical + two numbers     3  0.001280 -0.000917
13:   Clinical + HRV -> Clinical + HRV + two numbers     3  0.000183 -0.000774
14:                         HRV -> HRV + two numbers     4  0.000763 -0.001750
15:                               HRV -> Two numbers     4 -0.026000 -0.107000
16:                            P1 -> P3, all cohorts     4  0.000256 -0.002360
         hi    I2
      <num> <num>
 1: 1.38000  0.00
 2: 1.14000  0.00
 3: 2.62000  0.93
 4: 2.81000  0.94
 5: 2.25000  0.93
 6: 2.25000  0.93
 7: 3.34000  0.94
 8: 3.21000  0.94
 9: 0.08550  0.67
10: 0.09580  0.79
11: 0.00186  0.00
12: 0.00348  0.00
13: 0.00114  0.00
14: 0.00328  0.52
15: 0.05510  0.91
16: 0.00287  0.00

## Time-to-event
In MUSIC (491 patients, 112 deaths, median follow-up 1827 days) the out-of-fold C-index was 0.689 for P1 and 0.699 for P3; the paired difference was 0.000 (95% CI -0.013 to 0.014).

In UVA (1,225 patients, 121 deaths, median follow-up 1894 days) the out-of-fold C-index was 0.757 for P1 and 0.760 for P3; the paired difference was 0.009 (95% CI -0.003 to 0.023).

## Instrument properties
Across 1,547 patients and 216,168 valid blocks, 5 of 8 SPARK block features reached an ICC of 0.4 or more both for adjacent blocks and between the two halves of the recording (adjacent-pair ICC 0.27 to 0.76); for conventional HRV 9 of 9 did so.

In UVA a 10-minute block was fitted in a median of 0.46 s (90th percentile 0.59 s; i5-12500H, 16 GB, one thread per fit); 100.0% of the valid blocks converged, a 24-h recording took a median of 1.1 CPU-minutes, and 72.5% of the adults had an eligible window.

## Responsiveness (CAST RR, convergence of SD_p with RMSSD)
Key: <group>
        group   log_rmssd log_sd_p_med same_sign
       <char>       <num>        <num>    <lgcl>
1:        all -0.02451803   -0.5712573      TRUE
2:  encainide  0.01450684   -0.7045119     FALSE
3: flecainide -0.11614051   -0.8759664      TRUE
4: moricizine  0.02394238   -0.2401794     FALSE

## Pipeline controls
                control
                 <char>
 1:                null
 2:                null
 3:                null
 4:                null
 5:     positive_strong
 6:     positive_strong
 7:     positive_strong
 8: positive_configured
 9: positive_configured
10: positive_configured
11:          end_to_end
12:          end_to_end
13:          end_to_end
                                                                     check
                                                                    <char>
 1:        mean paired AUROC difference of the SPARK parameters is about 0
 2:                         bootstrap interval of that difference covers 0
 3:                                interval of the noise features covers 0
 4: the SPARK interval excludes 0 on the positive side in at most 10% of r
 5:           the known effect is recovered (logistic coefficient of sd_p)
 6:                 the SPARK group adds AUROC and its interval excludes 0
 7: the SPARK group ranks first: its gain exceeds the gain of the noise gr
 8:           the known effect is recovered (logistic coefficient of sd_p)
 9:       power study: share of replicates whose SPARK interval excludes 0
10: power study: mean AUROC gain of the SPARK group (smallest useful gain 
11:                                                     SPARK fits succeed
12: estimated log SD_p tracks the latent variable that scaled the simulate
13: the SPARK parameters add AUROC to the baseline and conventional HRV (s
       value   pass
       <num> <lgcl>
 1: -0.00179   TRUE
 2:  0.90500   TRUE
 3:  0.94000   TRUE
 4:  0.00000   TRUE
 5:  0.91500   TRUE
 6:  0.84500   TRUE
 7:  1.00000   TRUE
 8:  0.37300   TRUE
 9:  0.13000     NA
10:  0.00697     NA
11:  1.00000   TRUE
12:  0.96800   TRUE
13:  0.00639   TRUE

