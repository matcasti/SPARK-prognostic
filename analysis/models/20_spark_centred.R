# ==============================================================================
# 20_spark_centred.R -- What SPARK predicts by itself, with HRV, and with everything else; all combinations of the feature blocks; permutation and robustness analyses.
#   Rscript analysis/models/20_spark_centred.R [--dataset=music] [--set=strict|sens] [--cores=6] [--perms=200] [--repeats=10] [--boot=1000]
# Reads: analysis_table. Writes: results/spark_centred.rds (other datasets / sensitivity set: spark_centred_<dataset>[_sens]). Used in: Results: SPARK by itself, with HRV, with age and sex.
# Same data, same learner, same patient-grouped repeated CV as step 09; no hypothesis is tested with the models
# selected here; nothing is picked as "the best" combination: every combination is reported, and the permutation analyses give the null against which the observed values are read.
#   A  every non-empty combination of the feature blocks (G0 clinical, G1 HRV, G2 parameters, G3 latent-state summaries, G4 STATE): AUROC with cluster-bootstrap interval, and for every combination that contains
#      SPARK the paired gain over the same combination without SPARK; the named ladder: SPARK alone, SPARK + HRV, SPARK + everything, against HRV, clinical and clinical + HRV.
#   B  label permutation (outcome shuffled across patients): the null AUROC of each ladder model and of the largest of the SPARK-only models (family-wise); feature permutation (SPARK block shuffled across patients,
#      its columns kept together): the null of the gain from adding SPARK to clinical + HRV and to HRV.
#   C  robustness: gradient-boosted trees instead of the elastic net; Cox model C-index; stability of the elastic-net selection (bootstrap); one-feature-at-a-time AUROC with and without age, sex and clinical adjustment.
# Aggregates only; the out-of-fold predictions stay in results/ (patient level, git-ignored).
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
ds0 <- arg("dataset", cfg$models$validation$derivation); set <- arg("set", "strict"); dsn <- if (set == "sens") paste0(ds0, "_sens") else ds0
cores <- as.integer(arg("cores", min(cfg$cores, 6L))); perms <- as.integer(arg("perms", 200L)); repeats <- as.integer(arg("repeats", 10L)); nboot <- as.integer(arg("boot", 1000L)); seed <- cfg$seed
at <- read_result("analysis_table", cfg); if (is.null(at[[dsn]])) stop("No analysis table for '", dsn, "'", call. = FALSE)
tab <- as.data.table(at[[dsn]]$table); groups <- at[[dsn]]$groups; groups <- groups[groups != "G4"];      # STATE descriptors exist only where a perturbation is timed (VitalDB, a subset): they have their own analysis in step 10
 y <- tab$y; k <- cfg$models$cv$folds; inner <- cfg$models$cv$inner_folds; impute <- names(groups)[groups == "G0"]
allna <- names(groups)[vapply(names(groups), function(cl) all(is.na(tab[[cl]])), NA)]; if (length(allna)) { log_msg("features that do not exist in this dataset are left out: %s", paste(allna, collapse = ", ")); groups <- groups[!names(groups) %in% allna] }      # e.g. the 24-h circadian features in perioperative recordings
n_all <- nrow(tab); spark_cols <- names(groups)[groups %in% c("G2", "G3", "G4")]; tab <- tab[complete.cases(tab[, ..spark_cols])]; y <- tab$y      # SPARK features are never imputed: every model is compared on the same patients (those with all SPARK features)
blocks <- intersect(c("G0", "G1", "G2", "G3", "G4"), unique(groups)); spark_b <- intersect(c("G2", "G3"), blocks)
demo <- intersect(c("age", "sex_m"), names(tab)); if (length(demo) == 2L) { for (cl in demo) tab[[paste0(cl, "_d")]] <- tab[[cl]]; groups <- c(groups, setNames(rep("D", 2L), paste0(demo, "_d"))); impute <- c(impute, paste0(demo, "_d")) }      # D: age and sex alone, the cheapest clinical benchmark (copies of the G0 columns)
has_d <- any(groups == "D"); blocks_all <- c(if (has_d) "D", blocks)
lab <- function(b) paste(intersect(blocks_all, b), collapse = "+"); cols_of <- function(b) names(groups)[groups %in% b]
log_msg("%s: %d of %d patients with every SPARK feature, %d events; blocks %s; %d permutations, %d CV repetitions, %d workers", dsn, nrow(tab), n_all, sum(y), paste(blocks, collapse = " "), perms, repeats, cores)
fail_check <- function(r, what) { bad <- vapply(r, is_err, NA); if (any(bad)) stop(what, ": ", sum(bad), " task(s) failed, first: ", r[[which(bad)[1]]], call. = FALSE); r }

# ---- A. every combination of blocks ----------------------------------------------------------------------------------------
subs <- unlist(lapply(seq_along(blocks), function(m) combn(blocks, m, simplify = FALSE)), recursive = FALSE); if (has_d) subs <- c(subs, list("D", c("D", "G1"), c("D", spark_b), c("D", "G1", spark_b))); names(subs) <- vapply(subs, lab, "")
cv_one <- function(i, subs, groups, tab, impute, k, repeats, seed, inner) { cols <- names(groups)[groups %in% subs[[i]]]; cv_predict(tab, cols, y = "y", patient = "patient", impute = impute, k = k, repeats = repeats, seed = seed, inner_k = inner) }
t_a <- system.time(P <- fail_check(map_recordings(seq_along(subs), cv_one, cores = cores, subs = subs, groups = groups, tab = tab, impute = impute, k = k, repeats = repeats, seed = seed, inner = inner), "combinations"))[["elapsed"]]
names(P) <- names(subs); log_msg("A: %d combinations fitted (%.0f s)", length(P), t_a)
boot_ci <- function(p, B = nboot) { set.seed(seed); b <- replicate(B, { i <- sample.int(length(y), replace = TRUE); auroc(y[i], p[i]) }); quantile(b, c(0.025, 0.975), na.rm = TRUE) }
perf <- rbindlist(lapply(names(P), function(m) { pm <- rowMeans(P[[m]]); ci <- boot_ci(pm); data.table(model = m, n_features = length(cols_of(subs[[m]])), has_spark = any(subs[[m]] %in% spark_b), auroc = mean(apply(P[[m]], 2, function(p) auroc(y, p))), lo = ci[[1]], hi = ci[[2]],
  brier = mean(apply(P[[m]], 2, function(p) brier(y, p)))) }))
pd <- function(base, larger) { d <- paired_delta(y, rowMeans(P[[base]]), rowMeans(P[[larger]]), tab$patient, n = nboot, seed = seed); data.table(base = base, larger = larger, delta = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) }
screen <- rbindlist(lapply(names(subs)[vapply(subs, function(s) any(s %in% spark_b), NA)], function(m) { b <- setdiff(subs[[m]], spark_b); if (length(b)) pd(lab(b), m) }))      # gain from SPARK in every context that has something else
ladder <- list(`Clinical` = "G0", `HRV` = "G1", `Clinical + HRV` = c("G0", "G1"), `SPARK parameters (G2)` = "G2", `SPARK states (G3)` = "G3", `SPARK all (G2+G3)` = spark_b,
               `SPARK all + HRV` = c(spark_b, "G1"), `Clinical + SPARK all` = c("G0", spark_b), `Everything` = blocks)
if (has_d) ladder <- c(list(`Age + sex` = "D"), ladder, list(`Age + sex + HRV` = c("D", "G1"), `Age + sex + SPARK all` = c("D", spark_b), `Age + sex + HRV + SPARK all` = c("D", "G1", spark_b)))
ladder <- ladder[!duplicated(vapply(ladder, lab, ""))]; ladder_names <- vapply(ladder, lab, "")
ladder_tab <- merge(data.table(label = names(ladder), model = unname(ladder_names)), perf, by = "model", sort = FALSE)
pairs <- list(c("HRV", "SPARK all (G2+G3)"), c("Clinical", "SPARK all (G2+G3)"), c("HRV", "SPARK all + HRV"), c("SPARK all (G2+G3)", "SPARK all + HRV"), c("Clinical", "Clinical + SPARK all"), c("Clinical + HRV", "Everything"), c("Age + sex", "Age + sex + SPARK all"), c("Age + sex", "Age + sex + HRV"), c("Age + sex + HRV", "Age + sex + HRV + SPARK all"), c("Age + sex", "Clinical"), c("Age + sex", "SPARK all (G2+G3)"))
pairs <- Filter(function(p) all(p %in% names(ladder)), pairs); ladder_deltas <- rbindlist(lapply(pairs, function(p) { d <- pd(ladder_names[[p[1]]], ladder_names[[p[2]]]); d[, `:=`(base_label = p[1], larger_label = p[2])] }))
retained <- rbindlist(lapply(list(c("Clinical", "SPARK all (G2+G3)"), c("Clinical + HRV", "SPARK all (G2+G3)"), c("Clinical", "SPARK all + HRV"), c("HRV", "SPARK all (G2+G3)")), function(pr) { if (!all(pr %in% names(ladder))) return(NULL); a <- rowMeans(P[[ladder_names[[pr[1]]]]]); b <- rowMeans(P[[ladder_names[[pr[2]]]]])
  est <- (auroc(y, b) - 0.5) / (auroc(y, a) - 0.5); set.seed(seed); bs <- replicate(nboot, { i <- sample.int(length(y), replace = TRUE); (auroc(y[i], b[i]) - 0.5) / (auroc(y[i], a[i]) - 0.5) })
  data.table(reference = pr[1], spark = pr[2], retained = est, lo = unname(quantile(bs, 0.025, na.rm = TRUE)), hi = unname(quantile(bs, 0.975, na.rm = TRUE))) }))      # share of the reference model's discrimination above chance (AUROC - 0.5) that the SPARK model retains
cat("\nShare of the reference discrimination (AUROC - 0.5) retained by SPARK:\n"); print(retained[, .(reference, spark, retained = round(retained, 2), lo = round(lo, 2), hi = round(hi, 2))])
cat("\nLadder (cross-validated AUROC, cluster bootstrap 95% interval):\n"); print(ladder_tab[, .(label, n_features, auroc = round(auroc, 3), lo = round(lo, 3), hi = round(hi, 3))])
cat("\nPaired differences along the ladder:\n"); print(ladder_deltas[, .(base_label, larger_label, delta = round(delta, 3), lo = round(lo, 3), hi = round(hi, 3))])
cat(sprintf("\nGain from SPARK over the same combination without it: %d contexts, median %.3f, range %.3f to %.3f; lower bound above 0 in %d\n", nrow(screen), median(screen$delta), min(screen$delta), max(screen$delta), sum(screen$lo > 0)))

# ---- B. permutations -------------------------------------------------------------------------------------------------------
obs1 <- function(m) auroc(y, P[[m]][, 1])                                                         # the permutation runs use one CV repetition: the observed values are read from the first repetition
key <- unique(c(ladder_names[["SPARK parameters (G2)"]], ladder_names[["SPARK states (G3)"]], ladder_names[["SPARK all (G2+G3)"]], ladder_names[["HRV"]], ladder_names[["Clinical"]], ladder_names[["SPARK all + HRV"]], ladder_names[["Everything"]]))
spark_only <- unique(ladder_names[c("SPARK parameters (G2)", "SPARK states (G3)", "SPARK all (G2+G3)")])
shuf <- list(`Clinical + HRV + SPARK all` = c("G0", "G1", spark_b), `HRV + SPARK all` = c("G1", spark_b)); sbase <- list(`Clinical + HRV + SPARK all` = c("G0", "G1"), `HRV + SPARK all` = "G1")
perm_one <- function(j, tab, groups, subs, key, shuf, impute, k, seed, inner) {
  set.seed(seed + 7919L * j); t1 <- data.table::copy(tab); t1[, y := sample(y)]
  lab_null <- vapply(key, function(m) { cols <- names(groups)[groups %in% subs[[m]]]; p <- cv_predict(t1, cols, y = "y", patient = "patient", impute = impute, k = k, repeats = 1L, seed = seed + j, inner_k = inner); auroc(t1$y, p[, 1]) }, numeric(1))
  sp <- names(groups)[groups %in% c("G2", "G3")]; t2 <- data.table::copy(tab); ord <- sample(nrow(t2)); for (cl in sp) data.table::set(t2, j = cl, value = tab[[cl]][ord])
  feat_null <- vapply(names(shuf), function(m) { cols <- names(groups)[groups %in% shuf[[m]]]; p <- cv_predict(t2, cols, y = "y", patient = "patient", impute = impute, k = k, repeats = 1L, seed = seed + j, inner_k = inner); auroc(t2$y, p[, 1]) }, numeric(1))
  list(label = lab_null, feature = feat_null) }
t_b <- system.time(PR <- fail_check(map_recordings(seq_len(perms), perm_one, cores = cores, tab = tab, groups = groups, subs = subs, key = key, shuf = shuf, impute = impute, k = k, seed = seed, inner = inner), "permutations"))[["elapsed"]]
log_msg("B: %d permutations (%.0f s)", perms, t_b)
Ln <- do.call(rbind, lapply(PR, `[[`, "label")); Fn <- do.call(rbind, lapply(PR, `[[`, "feature")); pv <- function(null, obs) (1 + sum(null >= obs, na.rm = TRUE)) / (1 + sum(!is.na(null)))
perm_label <- rbindlist(lapply(key, function(m) data.table(model = m, observed = obs1(m), null_mean = mean(Ln[, m]), null_q95 = unname(quantile(Ln[, m], 0.95)), p = pv(Ln[, m], obs1(m)))))
fwe_null <- apply(Ln[, spark_only, drop = FALSE], 1, max); fwe_obs <- max(vapply(spark_only, obs1, numeric(1)))
perm_fwe <- data.table(family = "largest AUROC among the SPARK-only models", observed = fwe_obs, null_mean = mean(fwe_null), null_q95 = unname(quantile(fwe_null, 0.95)), p = pv(fwe_null, fwe_obs), n_models = length(spark_only))
perm_feat <- rbindlist(lapply(names(shuf), function(m) { base <- lab(sbase[[m]]); obs_d <- obs1(lab(shuf[[m]])) - obs1(base); nd <- Fn[, m] - obs1(base)
  data.table(comparison = paste(base, "->", lab(shuf[[m]])), observed_gain = obs_d, null_mean = mean(nd), null_q95 = unname(quantile(nd, 0.95)), p = pv(nd, obs_d)) }))
cat("\nLabel permutation (null AUROC of models fitted to shuffled outcomes):\n"); print(perm_label[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\nFamily-wise (largest of the SPARK-only models):\n"); print(perm_fwe[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\nFeature permutation (SPARK block shuffled across patients), gain over the base:\n"); print(perm_feat[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])

# ---- C. robustness ---------------------------------------------------------------------------------------------------------
rob_sets <- unique(ladder_names[c("HRV", "Clinical + HRV", "SPARK all (G2+G3)", "SPARK all + HRV", "Everything")]); rob <- list()
if (requireNamespace("xgboost", quietly = TRUE)) {
  xgb_one <- function(i, subs, rob_sets, groups, tab, impute, k, seed, inner) { cols <- names(groups)[groups %in% subs[[rob_sets[i]]]]; cv_predict(tab, cols, y = "y", patient = "patient", impute = impute, k = k, repeats = 3L, seed = seed, learner = fit_predict_xgb, inner_k = inner) }
  PX <- tryCatch(fail_check(map_recordings(seq_along(rob_sets), xgb_one, cores = cores, subs = subs, rob_sets = rob_sets, groups = groups, tab = tab, impute = impute, k = k, seed = seed, inner = inner), "xgboost"), error = function(e) { log_msg("xgboost sensitivity skipped: %s", conditionMessage(e)); NULL })
  if (!is.null(PX)) { names(PX) <- rob_sets; rob$xgboost <- rbindlist(lapply(rob_sets, function(m) { ci <- { pm <- rowMeans(PX[[m]]); set.seed(seed); b <- replicate(nboot, { i <- sample.int(length(y), replace = TRUE); auroc(y[i], pm[i]) }); quantile(b, c(0.025, 0.975), na.rm = TRUE) }
    data.table(model = m, auroc = mean(apply(PX[[m]], 2, function(p) auroc(y, p))), lo = ci[[1]], hi = ci[[2]]) })); cat("\nGradient-boosted trees (same folds logic, 3 repetitions):\n"); print(rob$xgboost[, .(model, auroc = round(auroc, 3), lo = round(lo, 3), hi = round(hi, 3))]) } }
if (all(c("time_days", "event") %in% names(tab))) {
  cox_one <- function(i, subs, rob_sets, groups, tab, impute, k, seed, inner) { s <- subs[[rob_sets[i]]]; nested_cv_cox(tab, groups, setNames(list(s), "m"), impute = impute, k = k, repeats = 3L, seed = seed, inner_k = inner)[[1]] }
  PC <- tryCatch(fail_check(map_recordings(seq_along(rob_sets), cox_one, cores = cores, subs = subs, rob_sets = rob_sets, groups = groups, tab = tab, impute = impute, k = k, seed = seed, inner = inner), "Cox"), error = function(e) { log_msg("Cox sensitivity skipped: %s", conditionMessage(e)); NULL })
  if (!is.null(PC)) { names(PC) <- rob_sets; sm <- survival_summary(PC, tab$time_days, tab$event, tab$patient, pairs = Filter(function(p) all(p %in% rob_sets), lapply(pairs, function(p) unname(ladder_names[p]))), n_boot = nboot, seed = seed); rob$cox <- sm
    cat("\nCox models (out-of-fold C-index):\n"); print(sm$performance[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); if (!is.null(sm$deltas) && nrow(sm$deltas)) { cat("Paired C-index differences:\n"); print(sm$deltas[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]) } } }
stab_sets <- list(`SPARK all` = spark_b, `Everything` = blocks)
stab_one <- function(b, cols, tab, seed) { set.seed(seed + b); i <- sample.int(nrow(tab), replace = TRUE); X <- as.matrix(tab[i, ..cols]); for (cl in colnames(X)) { mm <- median(X[, cl], na.rm = TRUE); X[is.na(X[, cl]), cl] <- mm }
  f <- glmnet::cv.glmnet(cbind(X, pad = 0), tab$y[i], family = "binomial", alpha = 0.5, nfolds = 5); cf <- as.numeric(coef(f, s = "lambda.1se"))[-1][seq_along(cols)]; as.numeric(cf != 0) }
stability <- rbindlist(lapply(names(stab_sets), function(nm_) { cols <- cols_of(stab_sets[[nm_]]); r <- fail_check(map_recordings(seq_len(100L), stab_one, cores = cores, cols = cols, tab = tab, seed = seed), "stability")
  data.table(set = nm_, feature = cols, block = groups[cols], selection_freq = colMeans(do.call(rbind, r))) }))
cat("\nSelection frequency (100 bootstrap fits, elastic net, lambda.1se), SPARK features:\n"); print(stability[set == "SPARK all"][order(-selection_freq)][, .(feature, block, selection_freq)])
uni_cols <- cols_of(c("G1", spark_b)); g0n <- intersect(c("age", "sex_m"), names(tab)); g0f <- impute
adj <- function(x, cov) { d <- data.table(y = y, x = as.numeric(scale(x))); for (cl in cov) { v <- tab[[cl]]; d[[cl]] <- ifelse(is.na(v), median(v, na.rm = TRUE), v) }; f <- tryCatch(glm(reformulate(c("x", cov), "y"), data = d, family = binomial), error = function(e) NULL)
  if (is.null(f)) return(c(or = NA_real_, p = NA_real_)); s <- summary(f)$coefficients["x", ]; c(or = exp(s[["Estimate"]]), p = s[["Pr(>|z|)"]]) }
univariable <- rbindlist(lapply(uni_cols, function(cl) { x <- tab[[cl]]; a <- auroc(y, x); a1 <- adj(x, character()); a2 <- adj(x, g0n); a3 <- adj(x, g0f)
  data.table(feature = cl, block = unname(groups[cl]), auroc = a, p_wilcoxon = suppressWarnings(wilcox.test(x[y == 1], x[y == 0])$p.value), or_per_sd = a1[["or"]], or_age_sex = a2[["or"]], p_age_sex = a2[["p"]], or_clinical = a3[["or"]], p_clinical = a3[["p"]]) }))
univariable[, `:=`(q_wilcoxon = p.adjust(p_wilcoxon, "BH"), q_age_sex = p.adjust(p_age_sex, "BH"), q_clinical = p.adjust(p_clinical, "BH"))]
cat("\nOne feature at a time (BH-adjusted q across all features shown):\n"); print(univariable[order(p_wilcoxon)][, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])

out <- list(dataset = dsn, n = nrow(tab), events = sum(y), n_all = n_all, blocks = blocks, repeats = repeats, perms = perms, performance = perf, ladder = ladder_tab, ladder_deltas = ladder_deltas, retained = retained, screen = screen, perm_label = perm_label, perm_fwe = perm_fwe, perm_feature = perm_feat,
            robustness = rob, stability = stability, univariable = univariable, preds = lapply(P, rowMeans))
write_result(out, rname("spark_centred", ds0, set = set), cfg)
