# ==============================================================================
# 25_transport_two_numbers.R -- Does a simple score of age, sex and the two SPARK numbers travel between cohorts?
#   Rscript analysis/models/25_transport_two_numbers.R [--boot=2000]
# Reads: analysis_table. Writes: results/transport_two_numbers.rds. Used in: Results (transport of a SPARK score); supplement.
# The two Holter cohorts share the outcome (death within 3 years). An ordinary logistic model of age and sex, and one of age, sex and the two numbers (median log SD_p and log SD_s over the recording, in bpm on the log scale),
# is fitted in one cohort, frozen (coefficients kept) and applied unchanged to the other, in both directions. Reported for the target cohort: the AUROC (patient-cluster bootstrap), the paired difference between the
# models, and calibration of the frozen predictions (slope, intercept, observed-to-expected ratio) as they are and after the intercept alone is re-estimated in the target cohort (a recalibration that needs outcomes
# of the target cohort and shows how much of the miscalibration is a shift in baseline risk). Sensitivity: the two numbers standardised within each cohort, which removes a difference in level between devices but cannot
# be applied to a single patient. The two perioperative cohorts (VitalDB and MOVER, composite of death in hospital or ICU admission) are handled the same way when both
# analysis tables exist. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
nboot <- as.integer(arg("boot", 2000L)); seed <- cfg$seed; at <- read_result("analysis_table", cfg); out <- list()
map_cols <- c("log_sd_p_med", "log_sd_s_med"); sets <- list(`Age + sex` = c("age", "sex_m"), `Age + sex + two numbers` = c("age", "sex_m", map_cols), `Two numbers` = map_cols)
prep <- function(ds) { t <- as.data.table(at[[ds]]$table)[, c("patient", "y", "age", "sex_m", map_cols), with = FALSE]; t[complete.cases(t)] }
fit_one <- function(tr, cols) glm(reformulate(cols, "y"), binomial, data = tr)
pairs <- list(c(from = "music", to = "uvaholter"), c(from = "uvaholter", to = "music"))
if (all(c("vitaldb", "mover") %in% names(at))) pairs <- c(pairs, list(c(from = "vitaldb", to = "mover"), c(from = "mover", to = "vitaldb")))
for (pr in pairs) {
  tr0 <- prep(pr[["from"]]); te0 <- prep(pr[["to"]])
  for (std in c(FALSE, TRUE)) {
    tr <- copy(tr0); te <- copy(te0); if (std) { for (cl in map_cols) { set(tr, j = cl, value = as.numeric(scale(tr[[cl]]))); set(te, j = cl, value = as.numeric(scale(te[[cl]]))) } }
    P <- lapply(sets, function(cols) { f <- fit_one(tr, cols); as.numeric(predict(f, te, type = "response")) }); y <- te$y
    perf <- rbindlist(lapply(names(P), function(m) { b <- boot_patients(te$patient, function(r) auroc(y[r], P[[m]][r]), n = nboot, seed = seed); cal <- calibration(y, P[[m]])
      lp <- qlogis(pmin(pmax(P[[m]], 1e-6), 1 - 1e-6)); icpt <- unname(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial)))[1]); pr2 <- plogis(lp + icpt)
      data.table(model = m, auroc = b[["estimate"]], lo = b[["lo"]], hi = b[["hi"]], cal_slope = cal[["slope"]], cal_intercept = cal[["intercept"]], oe = cal[["oe"]], brier = brier(y, P[[m]]), brier_recalibrated = brier(y, pr2)) }))
    dl <- function(a, b) { d <- paired_delta(y, P[[a]], P[[b]], te$patient, n = nboot, seed = seed); data.table(base = a, larger = b, delta = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) }
    deltas <- rbindlist(list(dl("Age + sex", "Age + sex + two numbers"), dl("Age + sex", "Two numbers")))
    coefs <- as.data.table(coef(summary(fit_one(tr, sets[["Age + sex + two numbers"]])), complete = TRUE), keep.rownames = "term")[, .(term, coefficient = Estimate)]
    key <- paste0(pr[["from"]], "_to_", pr[["to"]], if (std) "_standardised" else "")
    out[[key]] <- list(from = pr[["from"]], to = pr[["to"]], standardised = std, n_train = nrow(tr), events_train = sum(tr$y), n_test = nrow(te), events_test = sum(y), performance = perf, deltas = deltas, coefficients = coefs)
    cat(sprintf("\n== %s -> %s%s: train %d (%d events), test %d (%d events) ==\n", pr[["from"]], pr[["to"]], if (std) " (two numbers standardised within cohort)" else "", nrow(tr), sum(tr$y), nrow(te), sum(y)))
    print(perf[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); print(deltas[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]) } }
write_result(out, "transport_two_numbers", cfg)
log_msg("written results/transport_two_numbers.rds")
