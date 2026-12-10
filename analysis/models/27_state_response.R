# ==============================================================================
# 27_state_response.R -- SPARK outside the stationary regime: does the response to a surgical stimulus, read with the STATE descriptors of the latent states, carry prognostic information?
#   Rscript analysis/models/27_state_response.R [--cores=3] [--repeats=20] [--boot=1000]
# Reads: analysis_table (G4 columns of VitalDB: dmax_incision, trec_incision, preturn_incision; step 06) and the open tables of VitalDB for the outcomes. Writes: results/state_response.rds.
# The resting amplitudes of the main analysis describe the series in its stationary state. STATE describes what happens when the system is perturbed: the largest departure of the two latent drives from their resting
# region after skin incision (Dmax, in stationary standard deviations), the time to return to it (Trec, capped at the 540-s horizon) and the probability of returning within the horizon (Preturn). Emergence is
# not used here (only Dmax is defined and only about a quarter of the cases have it). The analysed patients are those with every SPARK feature (the set of steps 20, 22 and 24) and the three incision descriptors.
# Same learner, cross-validation and paired AUROC differences as steps 20, 22 and 24. Outcomes: the composite of the main analysis (in-hospital death or an ICU stay) and the five complications of step 24; every
# model of every outcome is reported, none is selected. Also: the descriptors by outcome, their odds ratios per standard deviation (unadjusted, adjusted for age and sex, and for age, sex and the two amplitudes)
# and a likelihood-ratio test of the three descriptors. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
cores <- as.integer(arg("cores", min(cfg$cores, 3L))); repeats <- as.integer(arg("repeats", cfg$models$cv$repeats)); nboot <- as.integer(arg("boot", 1000L)); seed <- cfg$seed; k <- cfg$models$cv$folds; inner <- cfg$models$cv$inner_folds
at <- read_result("analysis_table", cfg); map_cols <- c("log_sd_p_med", "log_sd_s_med"); state_cols <- c("dmax_incision", "trec_incision", "preturn_incision")
fail_check <- function(r, what) { bad <- vapply(r, is_err, NA); if (any(bad)) stop(what, ": ", sum(bad), " task(s) failed, first: ", r[[which(bad)[1]]], call. = FALSE); r }
cv_one <- function(i, sets, tab, impute, k, repeats, seed, inner) cv_predict(tab, sets[[i]], y = "y", patient = "patient", impute = impute, k = k, repeats = repeats, seed = seed, inner_k = inner)

tab <- as.data.table(at$vitaldb$table); groups <- at$vitaldb$groups; groups <- groups[groups != "G4"]
allna <- names(groups)[vapply(names(groups), function(cl) all(is.na(tab[[cl]])), NA)]; groups <- groups[!names(groups) %in% allna]
spark <- names(groups)[groups %in% c("G2", "G3")]; n_all <- nrow(tab); tab <- tab[complete.cases(tab[, ..spark])]; n_spark <- nrow(tab); tab <- tab[complete.cases(tab[, ..state_cols])]
g0 <- names(groups)[groups == "G0"]; g1 <- names(groups)[groups == "G1"]; for (cl in c("age", "sex_m")) tab[[paste0(cl, "_d")]] <- tab[[cl]]; d <- c("age_d", "sex_m_d"); impute <- c(g0, d); tab[, case := as.integer(patient)]
log_msg("VitalDB: %d patients, %d with every SPARK feature, %d of them with the three incision descriptors (%d events of the composite)", n_all, n_spark, nrow(tab), sum(tab$y))
sets <- list(`Age + sex` = d, `Age + sex + STATE` = c(d, state_cols), `Age + sex + two numbers` = c(d, map_cols), `Age + sex + two numbers + STATE` = c(d, map_cols, state_cols), STATE = state_cols, `Two numbers` = map_cols, HRV = g1, `HRV + STATE` = c(g1, state_cols),
             SPARK = spark, `SPARK + STATE` = c(spark, state_cols), `Age + sex + SPARK` = c(d, spark), `Age + sex + SPARK + STATE` = c(d, spark, state_cols), `Clinical + HRV` = c(g0, g1), `Clinical + HRV + SPARK` = c(g0, g1, spark), `Clinical + HRV + SPARK + STATE` = c(g0, g1, spark, state_cols))
pairs <- list(c("Age + sex", "Age + sex + STATE"), c("Age + sex + two numbers", "Age + sex + two numbers + STATE"), c("HRV", "HRV + STATE"), c("SPARK", "SPARK + STATE"), c("Age + sex + SPARK", "Age + sex + SPARK + STATE"),
              c("Clinical + HRV + SPARK", "Clinical + HRV + SPARK + STATE"), c("Two numbers", "STATE"), c("HRV", "STATE"))
core_sets <- c("Age + sex", "Age + sex + STATE", "Age + sex + two numbers", "Age + sex + two numbers + STATE", "STATE", "HRV", "HRV + STATE", "Clinical + HRV + SPARK", "Clinical + HRV + SPARK + STATE")

run_outcome <- function(name, label, dat, yout, use_sets, use_pairs) {
  keep <- !is.na(yout); dd <- copy(dat[keep]); dd$y <- as.integer(yout[keep]); ev <- sum(dd$y)
  log_msg("%s: %d patients, %d events (%.1f%%); %d models, %d repetitions", name, nrow(dd), ev, 100 * mean(dd$y), length(use_sets), repeats)
  P <- fail_check(map_recordings(seq_along(use_sets), cv_one, cores = cores, sets = use_sets, tab = dd, impute = impute, k = k, repeats = repeats, seed = seed, inner = inner), name); names(P) <- names(use_sets); yy <- dd$y
  boot_ci <- function(p) { set.seed(seed); b <- replicate(nboot, { i <- sample.int(length(yy), replace = TRUE); auroc(yy[i], p[i]) }); quantile(b, c(0.025, 0.975), na.rm = TRUE) }
  perf <- rbindlist(lapply(names(P), function(m) { ci <- boot_ci(rowMeans(P[[m]])); data.table(model = m, n_features = length(use_sets[[m]]), auroc = mean(apply(P[[m]], 2, function(p) auroc(yy, p))), lo = ci[[1]], hi = ci[[2]]) }))
  pd <- function(b, l) { x <- paired_delta(yy, rowMeans(P[[b]]), rowMeans(P[[l]]), dd$patient, n = nboot, seed = seed); data.table(base = b, larger = l, delta = x[["estimate"]], lo = x[["lo"]], hi = x[["hi"]]) }
  deltas <- rbindlist(lapply(Filter(function(p) all(p %in% names(P)), use_pairs), function(p) pd(p[1], p[2])))
  cat(sprintf("\n== %s (%s): %d patients, %d events ==\n", name, label, nrow(dd), ev)); print(perf[, .(model, auroc = round(auroc, 3), lo = round(lo, 3), hi = round(hi, 3))]); print(deltas[, .(base, larger, delta = round(delta, 3), lo = round(lo, 3), hi = round(hi, 3))])
  list(name = name, label = label, n = nrow(dd), events = ev, rate = mean(dd$y), performance = perf, deltas = deltas) }

out <- list(n_all = n_all, n_spark = n_spark, n = nrow(tab), events = sum(tab$y))
# ---- (A) the descriptors: by outcome, odds ratios per standard deviation, likelihood-ratio tests ---------------------------------------------------------------------------------------------
lab <- c(dmax_incision = "Dmax at incision (stationary SD)", trec_incision = "Trec at incision (s)", preturn_incision = "Probability of return within 540 s")
q <- function(x) quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
desc <- rbindlist(lapply(state_cols, function(v) data.table(descriptor = lab[[v]], no_event_med = q(tab[y == 0][[v]])[[1]], no_event_q1 = q(tab[y == 0][[v]])[[2]], no_event_q3 = q(tab[y == 0][[v]])[[3]], event_med = q(tab[y == 1][[v]])[[1]], event_q1 = q(tab[y == 1][[v]])[[2]], event_q3 = q(tab[y == 1][[v]])[[3]], auroc = auroc(tab$y, tab[[v]]))))
dat <- copy(tab); for (cl in c(g0, d)) if (anyNA(dat[[cl]])) set(dat, which(is.na(dat[[cl]])), cl, median(dat[[cl]], na.rm = TRUE)); for (v in c(state_cols, map_cols)) set(dat, j = paste0("z_", v), value = as.numeric(scale(dat[[v]])))
orsd <- function(v, adj) { f <- glm(reformulate(c(paste0("z_", v), adj), "y"), binomial, data = dat); b <- coef(summary(f))[2, ]; e <- exp(b[["Estimate"]] + c(0, -1, 1) * qnorm(0.975) * b[["Std. Error"]]); data.table(or = e[1], lo = e[2], hi = e[3], p = b[["Pr(>|z|)"]]) }
ors <- rbindlist(lapply(state_cols, function(v) rbindlist(list(cbind(data.table(descriptor = lab[[v]], adjusted_for = "none"), orsd(v, character())), cbind(data.table(descriptor = lab[[v]], adjusted_for = "age and sex"), orsd(v, d)),
  cbind(data.table(descriptor = lab[[v]], adjusted_for = "age, sex and the two amplitudes"), orsd(v, c(d, paste0("z_", map_cols))))))))
lrt_one <- function(base_cols, label) { m0 <- suppressWarnings(glm(reformulate(base_cols, "y"), binomial, dat)); m1 <- suppressWarnings(glm(reformulate(c(base_cols, state_cols), "y"), binomial, dat)); chi <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))
  data.table(adjusted_for = label, n = nrow(dat), events = sum(dat$y), lr_chisq = chi, df = length(state_cols), p = pchisq(chi, length(state_cols), lower.tail = FALSE)) }
lrt <- rbindlist(list(lrt_one(d, "age and sex"), lrt_one(c(d, map_cols), "age, sex and the two amplitudes"), lrt_one(c(g0, g1), "clinical battery and HRV"), lrt_one(c(g0, g1, map_cols), "clinical battery, HRV and the two amplitudes")))
cat("\nDescriptors by outcome:\n"); print(desc[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); cat("\nOdds ratio per SD:\n"); print(ors[, .(descriptor, adjusted_for, or = round(or, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))]); cat("\nLikelihood-ratio tests of the three descriptors:\n"); print(lrt[, .(adjusted_for, lr_chisq = round(lr_chisq, 1), p = signif(p, 2))])
rho <- cor(tab[, ..state_cols], tab[, ..map_cols], method = "spearman"); cat("\nSpearman correlation of the descriptors with the resting amplitudes:\n"); print(round(rho, 2))
out$descriptors <- desc; out$odds_per_sd <- ors; out$lrt <- lrt; out$spearman <- data.table(descriptor = lab[state_cols], log_sd_p = rho[, "log_sd_p_med"], log_sd_s = rho[, "log_sd_s_med"])
# ---- (B) discrimination: the composite and the complications ---------------------------------------------------------------------------------------------------------------------------------
oc <- vitaldb_outcomes(tab$case); outc <- list(aki = "Acute kidney injury (creatinine)", anaemia = "Severe anaemia (haemoglobin < 8 g/dL)", liver = "Liver injury (AST > 120 U/L)", icu2 = "Intensive-care stay of 2 days or more", stay14 = "Hospital stay of 14 days or more")
out$composite <- run_outcome("composite", "In-hospital death or an intensive-care stay", tab, tab$y, sets, pairs)
out$complications <- lapply(names(outc), function(nm) run_outcome(nm, outc[[nm]], tab, oc[[nm]][match(tab$case, oc$case)], sets[core_sets], Filter(function(p) all(p %in% core_sets), pairs))); names(out$complications) <- names(outc)
write_result(out, "state_response", cfg); log_msg("written results/state_response.rds")
