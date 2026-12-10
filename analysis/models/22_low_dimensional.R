# ==============================================================================
# 22_low_dimensional.R -- Does a two-number summary of SPARK add to age and sex, to conventional HRV and to the clinical battery? How much does SPARK overlap with HRV? Who is left out by the cohort rules?
#   Rscript analysis/models/22_low_dimensional.R [--cores=6] [--repeats=20] [--boot=2000]
# Reads: analysis_table, rr_qc. Writes: results/low_dimensional.rds. Used in: Results: a low-dimensional summary; overlap with HRV; who is analysed (supplement).
# (A) The full SPARK blocks have 22-27 candidate features for 70-90 events in the Holter cohorts, so a null increment could come from dilution or overfitting. Here the whole of SPARK is replaced by the two numbers of the autonomic map
#     (median log SD_p and median log SD_s over the recording): same patients as step 20 (those with every SPARK feature), same learner and cross-validation as step 09; paired AUROC differences with a patient-cluster
#     bootstrap interval, and a likelihood-ratio test of the two numbers in an ordinary logistic model (clinical covariates imputed with the median).
# (B) Overlap with HRV: Spearman correlation of the two numbers with each HRV index, and the share of the variance of every SPARK feature that the nine HRV indices explain (rank-based multiple R2).
#     The test is repeated with the HRV indices and the two numbers as normal scores.
# (C) Selection: outcome rate and age of the patients kept by the cohort rules and of those left out, by the first rule that failed (patients with an evaluable outcome). Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
cores <- as.integer(arg("cores", min(cfg$cores, 6L))); repeats <- as.integer(arg("repeats", cfg$models$cv$repeats)); nboot <- as.integer(arg("boot", 2000L)); seed <- cfg$seed; k <- cfg$models$cv$folds; inner <- cfg$models$cv$inner_folds
at <- read_result("analysis_table", cfg); rq <- as.data.table(read_result("rr_qc", cfg)$table)
map_cols <- c("log_sd_p_med", "log_sd_s_med"); datasets <- intersect(c("music", "uvaholter", "vitaldb", "mover", "vitaldb_120"), names(at)); out <- list()
fail_check <- function(r, what) { bad <- vapply(r, is_err, NA); if (any(bad)) stop(what, ": ", sum(bad), " task(s) failed, first: ", r[[which(bad)[1]]], call. = FALSE); r }
cv_one <- function(i, sets, tab, impute, k, repeats, seed, inner) cv_predict(tab, sets[[i]], y = "y", patient = "patient", impute = impute, k = k, repeats = repeats, seed = seed, inner_k = inner)

for (ds in datasets) {
  tab <- as.data.table(at[[ds]]$table); groups <- at[[ds]]$groups; groups <- groups[groups != "G4"]
  allna <- names(groups)[vapply(names(groups), function(cl) all(is.na(tab[[cl]])), NA)]; groups <- groups[!names(groups) %in% allna]
  spark_cols <- names(groups)[groups %in% c("G2", "G3")]; n_all <- nrow(tab); tab <- tab[complete.cases(tab[, ..spark_cols])]; y <- tab$y      # the patients of step 20
  impute <- names(groups)[groups == "G0"]; g0 <- impute; g1 <- names(groups)[groups == "G1"]
  demo <- intersect(c("age", "sex_m"), names(tab)); for (cl in demo) tab[[paste0(cl, "_d")]] <- tab[[cl]]; d_cols <- paste0(demo, "_d"); impute <- c(impute, d_cols)
  sets <- list(`Age + sex` = d_cols, `Age + sex + two numbers` = c(d_cols, map_cols), `HRV` = g1, `HRV + two numbers` = c(g1, map_cols), `Age + sex + HRV` = c(d_cols, g1), `Age + sex + HRV + two numbers` = c(d_cols, g1, map_cols),
               `Clinical` = g0, `Clinical + two numbers` = c(g0, map_cols), `Clinical + HRV` = c(g0, g1), `Clinical + HRV + two numbers` = c(g0, g1, map_cols), `Two numbers` = map_cols)
  sets <- sets[vapply(sets, function(s) length(s) > 0, NA)]
  if (setequal(g0, demo)) sets <- sets[!grepl("^Clinical", names(sets))]            # UVA: the clinical baseline is age and sex, already in the first rows
  log_msg("%s: %d of %d patients with every SPARK feature, %d events; %d models, %d CV repetitions", ds, nrow(tab), n_all, sum(y), length(sets), repeats)
  P <- fail_check(map_recordings(seq_along(sets), cv_one, cores = cores, sets = sets, tab = tab, impute = impute, k = k, repeats = repeats, seed = seed, inner = inner), "models"); names(P) <- names(sets)
  boot_ci <- function(p) { set.seed(seed); b <- replicate(nboot, { i <- sample.int(length(y), replace = TRUE); auroc(y[i], p[i]) }); quantile(b, c(0.025, 0.975), na.rm = TRUE) }
  perf <- rbindlist(lapply(names(P), function(m) { ci <- boot_ci(rowMeans(P[[m]])); data.table(model = m, n_features = length(sets[[m]]), auroc = mean(apply(P[[m]], 2, function(p) auroc(y, p))), lo = ci[[1]], hi = ci[[2]]) }))
  pd <- function(base, larger) { d <- paired_delta(y, rowMeans(P[[base]]), rowMeans(P[[larger]]), tab$patient, n = nboot, seed = seed); data.table(base = base, larger = larger, delta = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) }
  pairs <- Filter(function(p) all(p %in% names(P)), list(c("Age + sex", "Age + sex + two numbers"), c("HRV", "HRV + two numbers"), c("Age + sex + HRV", "Age + sex + HRV + two numbers"), c("Clinical", "Clinical + two numbers"),
                                                          c("Clinical + HRV", "Clinical + HRV + two numbers"), c("HRV", "Two numbers"), c("Age + sex", "Two numbers")))
  deltas <- rbindlist(lapply(pairs, function(p) pd(p[1], p[2])))
  # likelihood-ratio test of the two numbers (2 degrees of freedom) in an ordinary logistic model; clinical covariates imputed with the median, as in the cross-validated models
  dat <- copy(tab); for (cl in c(g0, d_cols)) if (anyNA(dat[[cl]])) set(dat, which(is.na(dat[[cl]])), cl, median(dat[[cl]], na.rm = TRUE))
  # the same test with the HRV indices and the two numbers replaced by their normal scores (rank-based): a few extreme values (artefacts such as a median heart rate of 240/min) can drive the test on the raw scale
  ns <- function(v) qnorm((rank(v, na.last = "keep") - 0.5) / sum(!is.na(v))); dat_r <- copy(dat); for (cl in c(g1, map_cols)) set(dat_r, j = cl, value = ns(dat_r[[cl]]))
  chi_of <- function(base_cols, d) { m0 <- suppressWarnings(glm(reformulate(base_cols, "y"), binomial, d)); m1 <- suppressWarnings(glm(reformulate(c(base_cols, map_cols), "y"), binomial, d)); 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0))) }
  lrt_one <- function(base_cols, label) { chi <- chi_of(base_cols, dat); chr <- chi_of(base_cols, dat_r)
    data.table(adjusted_for = label, n = nrow(dat), events = sum(y), lr_chisq = chi, df = 2L, p = pchisq(chi, 2, lower.tail = FALSE), lr_chisq_ranked = chr, p_ranked = pchisq(chr, 2, lower.tail = FALSE)) }
  lrt <- rbindlist(list(lrt_one(d_cols, "age and sex"), lrt_one(c(d_cols, g1), "age, sex and HRV"), if (!setequal(g0, demo)) lrt_one(g0, "clinical battery"), if (!setequal(g0, demo)) lrt_one(c(g0, g1), "clinical battery and HRV")))
  # overlap with HRV
  rk <- function(x) rank(x, na.last = "keep"); h <- g1
  rho <- rbindlist(lapply(map_cols, function(m) rbindlist(lapply(h, function(cl) data.table(map_feature = m, hrv_index = cl, spearman = suppressWarnings(cor(tab[[m]], tab[[cl]], method = "spearman", use = "complete.obs")))))))
  r2_of <- function(f) { ok <- complete.cases(tab[, c(f, h), with = FALSE]); X <- as.data.frame(lapply(tab[ok, h, with = FALSE], rk)); z <- rk(tab[[f]][ok]); summary(lm(z ~ ., data = X))$adj.r.squared }
  r2 <- data.table(feature = spark_cols, group = unname(groups[spark_cols])); r2[, r2_hrv := vapply(feature, r2_of, 0)]
  # selection by the cohort rules (patients with an evaluable outcome)
  s <- rq[dataset == ds & r_evaluable_outcome %in% TRUE & !is.na(death_3y)]; s[, reason := ifelse(eligible %in% TRUE, "kept", paste0("left out: ", first_failed))]
  sel <- s[, .(n = .N, events = sum(death_3y == 1), event_rate = mean(death_3y == 1), median_age = median(age, na.rm = TRUE)), by = reason][order(-n)]
  sel_all <- rbind(sel[reason == "kept"], s[reason != "kept", .(reason = "left out (any rule)", n = .N, events = sum(death_3y == 1), event_rate = mean(death_3y == 1), median_age = median(age, na.rm = TRUE))], sel[reason != "kept"])
  cat(sprintf("\n== %s ==\n", ds)); print(perf[, .(model, n_features, auroc = round(auroc, 3), lo = round(lo, 3), hi = round(hi, 3))]); print(deltas[, .(base, larger, delta = round(delta, 3), lo = round(lo, 3), hi = round(hi, 3))])
  print(lrt[, .(adjusted_for, lr_chisq = round(lr_chisq, 1), p = signif(p, 2), lr_chisq_ranked = round(lr_chisq_ranked, 1), p_ranked = signif(p_ranked, 2))]); cat(sprintf("rank R2 of SPARK features on the nine HRV indices: median %.2f (range %.2f to %.2f); log SD_p %.2f, log SD_s %.2f\n", median(r2$r2_hrv), min(r2$r2_hrv), max(r2$r2_hrv), r2[feature == "log_sd_p_med"]$r2_hrv, r2[feature == "log_sd_s_med"]$r2_hrv))
  print(sel_all[, .(reason, n, events, event_rate = round(event_rate, 3), median_age)])
  out[[ds]] <- list(n = nrow(tab), events = sum(y), n_all = n_all, performance = perf, deltas = deltas, lrt = lrt, spearman = rho, r2_hrv = r2, selection = sel_all)
}
write_result(out, "low_dimensional", cfg)
log_msg("written results/low_dimensional.rds")
