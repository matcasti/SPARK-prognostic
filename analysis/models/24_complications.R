# ==============================================================================
# 24_complications.R -- Other outcomes than death: postoperative complications in VitalDB and the mode of death in MUSIC.
#   Rscript analysis/models/24_complications.R [--cores=6] [--repeats=20] [--boot=1000]
# Reads: analysis_table; the open tables of VitalDB (cases.csv, labs.csv) and of MUSIC (subject-info.csv) to define the outcomes (only counts and model results are written). Writes: results/complications.rds.
# VitalDB (features: the last two hours of anaesthesia minus the final ten minutes; outcomes after the end of anaesthesia, so nothing in a feature uses the outcome):
#   aki             creatinine rise of 0.3 mg/dL or more within 48 h, or 1.5 times the baseline within 7 days (KDIGO creatinine criteria); baseline = pre-operative creatinine (< 4 mg/dL); evaluable if creatinine was measured in the 7 days
#   anaemia         haemoglobin < 8 g/dL within 7 days, among patients with a baseline of 8 g/dL or more and a measurement
#   liver           aspartate aminotransferase > 120 U/L (about three times the upper limit) within 7 days, among patients with a baseline of 120 or less and a measurement
#   icu2            intensive-care stay of two days or more (all cases)
#   stay14          postoperative hospital stay of 14 days or more, among patients discharged alive
#   Laboratory outcomes are evaluable only when the test was ordered, which depends on the clinical course: reported as a limit.
# MUSIC (features: the 24-h recording; outcome within 3 years, other causes counted as no event): sudden cardiac death, pump-failure death, non-cardiac death.
# Same learner, cross-validation and paired AUROC differences as steps 20 and 22; the clinical baseline of each dataset (G0) is the one of the main analysis. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
cores <- as.integer(arg("cores", min(cfg$cores, 6L))); repeats <- as.integer(arg("repeats", cfg$models$cv$repeats)); nboot <- as.integer(arg("boot", 1000L)); seed <- cfg$seed; k <- cfg$models$cv$folds; inner <- cfg$models$cv$inner_folds
at <- read_result("analysis_table", cfg); map_cols <- c("log_sd_p_med", "log_sd_s_med")
fail_check <- function(r, what) { bad <- vapply(r, is_err, NA); if (any(bad)) stop(what, ": ", sum(bad), " task(s) failed, first: ", r[[which(bad)[1]]], call. = FALSE); r }
cv_one <- function(i, sets, tab, impute, k, repeats, seed, inner) cv_predict(tab, sets[[i]], y = "y", patient = "patient", impute = impute, k = k, repeats = repeats, seed = seed, inner_k = inner)

# ---- prepared feature table of a dataset: the patients with every SPARK feature, column sets by name ---------------------------------------------------------------------------------------
prep <- function(ds) {
  tab <- as.data.table(at[[ds]]$table); groups <- at[[ds]]$groups; groups <- groups[groups != "G4"]
  allna <- names(groups)[vapply(names(groups), function(cl) all(is.na(tab[[cl]])), NA)]; groups <- groups[!names(groups) %in% allna]
  spark <- names(groups)[groups %in% c("G2", "G3")]; tab <- tab[complete.cases(tab[, ..spark])]
  g0 <- names(groups)[groups == "G0"]; g1 <- names(groups)[groups == "G1"]; demo <- intersect(c("age", "sex_m"), names(tab)); for (cl in demo) tab[[paste0(cl, "_d")]] <- tab[[cl]]
  d <- paste0(demo, "_d"); list(tab = tab, impute = c(g0, d), sets = list(`Age + sex` = d, `Age + sex + two numbers` = c(d, map_cols), `Age + sex + SPARK` = c(d, spark), HRV = g1, SPARK = spark, `Two numbers` = map_cols, `HRV + SPARK` = c(g1, spark),
       `Age + sex + HRV` = c(d, g1), `Age + sex + HRV + SPARK` = c(d, g1, spark), Clinical = g0, `Clinical + HRV` = c(g0, g1), `Clinical + HRV + SPARK` = c(g0, g1, spark)), g0 = g0) }

#' One outcome: cross-validated models on the patients with an evaluable outcome; performance, paired differences and odds ratios for halving the SPARK amplitudes and the conventional indices.
run_outcome <- function(name, label, tab, yout, impute, sets, pairs, min_events = 25L) {
  keep <- !is.na(yout); d <- copy(tab[keep]); d$y <- as.integer(yout[keep]); ev <- sum(d$y)
  if (ev < min_events) { log_msg("%s: %d events, below %d: not modelled", name, ev, min_events); return(list(name = name, label = label, n = nrow(d), events = ev, modelled = FALSE)) }
  log_msg("%s: %d patients, %d events (%.1f%%); %d models, %d repetitions", name, nrow(d), ev, 100 * mean(d$y), length(sets), repeats)
  P <- fail_check(map_recordings(seq_along(sets), cv_one, cores = cores, sets = sets, tab = d, impute = impute, k = k, repeats = repeats, seed = seed, inner = inner), name); names(P) <- names(sets); yy <- d$y
  boot_ci <- function(p) { set.seed(seed); b <- replicate(nboot, { i <- sample.int(length(yy), replace = TRUE); auroc(yy[i], p[i]) }); quantile(b, c(0.025, 0.975), na.rm = TRUE) }
  perf <- rbindlist(lapply(names(P), function(m) { ci <- boot_ci(rowMeans(P[[m]])); data.table(model = m, n_features = length(sets[[m]]), auroc = mean(apply(P[[m]], 2, function(p) auroc(yy, p))), lo = ci[[1]], hi = ci[[2]]) }))
  pd <- function(b, l) { x <- paired_delta(yy, rowMeans(P[[b]]), rowMeans(P[[l]]), d$patient, n = nboot, seed = seed); data.table(base = b, larger = l, delta = x[["estimate"]], lo = x[["lo"]], hi = x[["hi"]]) }
  deltas <- rbindlist(lapply(Filter(function(p) all(p %in% names(P)), pairs), function(p) pd(p[1], p[2])))
  demo <- intersect(c("age_d", "sex_m_d"), names(d)); d[, `:=`(sd_p = exp(log_sd_p_med), sd_s = exp(log_sd_s_med))]
  orh <- function(v) { f0 <- glm(y ~ I(log2(d[[v]])), binomial, data = d); f1 <- glm(reformulate(c(paste0("I(log2(", v, "))"), demo), "y"), binomial, data = d)
    g <- function(f) { b <- coef(summary(f))[2, ]; e <- exp(-(b[["Estimate"]] + c(0, -1, 1) * qnorm(0.975) * b[["Std. Error"]])); c(e[1], min(e[2:3]), max(e[2:3])) }; o0 <- g(f0); o1 <- g(f1)
    data.table(index = v, or = o0[1], or_lo = o0[2], or_hi = o0[3], or_adj = o1[1], or_adj_lo = o1[2], or_adj_hi = o1[3]) }
  ors <- rbindlist(lapply(intersect(c("sd_p", "sd_s", "sdnn_ms_med", "rmssd_ms_med"), names(d)), orh)); ors[, index := c(sd_p = "SD_p", sd_s = "SD_s", sdnn_ms_med = "SDNN", rmssd_ms_med = "RMSSD")[index]]
  cat(sprintf("\n== %s (%s): %d patients, %d events ==\n", name, label, nrow(d), ev)); print(perf[, .(model, auroc = round(auroc, 3), lo = round(lo, 3), hi = round(hi, 3))]); print(deltas[, .(base, larger, delta = round(delta, 3), lo = round(lo, 3), hi = round(hi, 3))])
  print(ors[, .(index, or_adj = sprintf("%.2f (%.2f-%.2f)", or_adj, or_adj_lo, or_adj_hi))])
  list(name = name, label = label, n = nrow(d), events = ev, rate = mean(d$y), modelled = TRUE, performance = perf, deltas = deltas, odds_halving = ors) }

pairs_main <- list(c("Age + sex", "Age + sex + two numbers"), c("Age + sex", "Age + sex + SPARK"), c("HRV", "SPARK"), c("HRV", "HRV + SPARK"), c("Age + sex + HRV", "Age + sex + HRV + SPARK"), c("Clinical", "Clinical + HRV"), c("Clinical + HRV", "Clinical + HRV + SPARK"))
out <- list()

# ---- VitalDB: postoperative complications ------------------------------------------------------------------------------------------------------------------------------------
if (!is.null(at$vitaldb)) {
  v <- prep("vitaldb"); tab <- v$tab; tab[, case := as.integer(patient)]
  oc <- vitaldb_outcomes(tab$case)                                           # definitions: R/models/vitaldb_outcomes.R (shared with step 27)
  outc <- list(aki = "Acute kidney injury (creatinine)", anaemia = "Severe anaemia (haemoglobin < 8 g/dL)", liver = "Liver injury (AST > 120 U/L)", icu2 = "Intensive-care stay of 2 days or more", stay14 = "Hospital stay of 14 days or more")
  out$vitaldb <- lapply(names(outc), function(nm) { yv <- oc[[nm]][match(tab$case, oc$case)]; run_outcome(nm, outc[[nm]], tab, yv, v$impute, v$sets, pairs_main) }); names(out$vitaldb) <- names(outc)
}

# ---- MOVER: the outcomes beside the composite -------------------------------------------------------------------------------------------------------------------------------
if (!is.null(at$mover)) {
  v <- prep("mover"); tab <- v$tab
  cl <- fread(file.path(cfg$paths$data, "mover", "clinical.csv"), colClasses = list(character = c("LOG_ID", "PAT_ID"))); cl <- cl[match(tab$patient, LOG_ID)]
  outc <- list(death = "Death in hospital", icu = "ICU admission flag", stay14 = "Hospital stay of 14 days or more", aki = "Acute kidney injury (creatinine)")
  ys <- list(death = cl$death_inhosp, icu = cl$icu_flag, stay14 = cl$stay14, aki = cl$aki)
  out$mover <- lapply(names(outc), function(nm) run_outcome(nm, outc[[nm]], tab, ys[[nm]], v$impute, v$sets, pairs_main)); names(out$mover) <- names(outc)
}

# ---- MUSIC: mode of death ---------------------------------------------------------------------------------------------------------------------------------------------------------
if (!is.null(at$music)) {
  m <- prep("music"); tab <- m$tab; info <- fread(file.path("data-raw", "music", "subject-info.csv"), sep = ";", encoding = "UTF-8"); nm <- names(info)
  ci <- info[[grep("Cause of death", nm)]]; id <- as.character(info[[grep("Patient ID", nm)]]); cause <- ci[match(tab$patient, id)]
  sets <- m$sets[c("Age + sex", "Age + sex + two numbers", "HRV", "Two numbers", "Clinical", "Clinical + HRV")]; sets[["Clinical + HRV + two numbers"]] <- c(m$g0, names(at$music$groups)[at$music$groups == "G1"], map_cols)
  pairs_m <- list(c("Age + sex", "Age + sex + two numbers"), c("HRV", "Two numbers"), c("Clinical + HRV", "Clinical + HRV + two numbers"), c("Clinical", "Clinical + HRV"))
  mode <- list(scd = list("Sudden cardiac death", ifelse(tab$y == 1, as.integer(cause %in% 3), 0L)), pump = list("Pump-failure death", ifelse(tab$y == 1, as.integer(cause %in% c(6, 7)), 0L)), noncardiac = list("Non-cardiac death", ifelse(tab$y == 1, as.integer(cause %in% 1), 0L)))
  out$music <- lapply(names(mode), function(nm) run_outcome(nm, mode[[nm]][[1]], tab, mode[[nm]][[2]], m$impute, sets, pairs_m, min_events = 20L)); names(out$music) <- names(mode)
}
write_result(out, "complications", cfg); log_msg("written results/complications.rds")
