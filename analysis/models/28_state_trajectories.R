# ==============================================================================
# 28_state_trajectories.R -- What the response to the surgical incision looks like in the latent states of SPARK: the distance of the two drives from their resting region over time, by outcome.
#   Rscript analysis/models/28_state_trajectories.R [--per-group=300] [--cores=3]
# Reads: analysis_table (VitalDB patients of step 27), the incision segments of data/vitaldb_events and their windows (prep_qc.csv). Writes: results/state_trajectories.rds (curves; the two example traces stay in
# results/, which is git-ignored, and only the figure is a deliverable). Used in: Figure 6 (response to the incision).
# For a seeded random sample of `--per-group` patients with the composite outcome (in-hospital death or an ICU stay) and as many without it, among those analysed in step 27, each incision segment is processed as
# in step 06: a SPARK fit to the rest window alone gives the stationary variances and time constants, a fit to the whole segment gives the latent states, each drive is centred on its mean in the rest window and
# divided by its stationary SD, and the distance of the pair from the rest centre, smoothed over 5 s, is followed from 10 minutes before the incision to 15 minutes after it. Per group and per 10-s bin: the median,
# the quartiles and a bootstrap interval of the median (300 resamples of patients). Also, from the same segments, the descriptors Dmax and Trec of the draws-based estimator are the ones of step 06 (not recomputed).
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
per_group <- as.integer(arg("per-group", 300L)); cores <- as.integer(arg("cores", min(cfg$cores, 3L))); seed <- cfg$seed
at <- read_result("analysis_table", cfg); tab <- as.data.table(at$vitaldb$table); groups <- at$vitaldb$groups; groups <- groups[groups != "G4"]
allna <- names(groups)[vapply(names(groups), function(cl) all(is.na(tab[[cl]])), NA)]; groups <- groups[!names(groups) %in% allna]; spark <- names(groups)[groups %in% c("G2", "G3")]
state_cols <- c("dmax_incision", "trec_incision", "preturn_incision"); tab <- tab[complete.cases(tab[, ..spark]) & complete.cases(tab[, ..state_cols])]; tab[, case := as.integer(patient)]
qc <- fread(file.path(cfg$paths$data, "vitaldb_events", "prep_qc.csv")); qc <- qc[status == "ok" & event == "incision" & case %in% tab$case]; tab <- tab[case %in% qc$case]
pick <- with_seed(seed, rbindlist(lapply(c(0L, 1L), function(g) { x <- tab[y == g]; x[sample.int(nrow(x), min(per_group, nrow(x)))] }))); qc <- merge(qc, pick[, .(case, y, trec_incision, dmax_incision)], by = "case")
log_msg("%d incision segments: %d with and %d without the outcome", nrow(qc), sum(qc$y == 1), sum(qc$y == 0))
bins <- seq(-600, 900, by = 10)
one <- function(i, qc, bins) {
  q <- qc[i]; rec <- fread(sprintf("data/vitaldb_events/%04d_incision.csv", q$case), select = c("time", "rri")); dy <- rec$rri; tt <- rec$time; r_idx <- tt >= q$rest_start & tt < q$rest_end; if (sum(r_idx) < 200 || length(dy) < 300) return(NULL)
  sr <- prepare_series(dy[r_idx]); fr <- fit_variant(sr, model_spec("M3"), full = FALSE); if (!isTRUE(fr$ok)) return(NULL); sf <- prepare_series(dy); ff <- fit_variant(sf, model_spec("M3")); if (!isTRUE(ff$ok)) return(NULL)
  V <- c(sr$priors$energy_ratio * fr$sig2, fr$sig2); g <- to_grid1(tt, ff$X_p, ff$X_s, ff$X_p_var, ff$X_s_var); r <- g$t >= q$rest_start & g$t < q$rest_end; if (sum(r) < 30) return(NULL)
  cp <- mean(g$xp[r]); cs <- mean(g$xs[r]); u <- (g$xp - cp) / sqrt(V[1]); v <- (g$xs - cs) / sqrt(V[2]); d <- dist_of(u, v, 5); rel <- g$t - q$pert_start
  dd <- approx(rel, d, xout = bins, rule = 1)$y; up <- approx(rel, 60 * (g$xp - cp), xout = bins, rule = 1)$y; us <- approx(rel, 60 * (g$xs - cs), xout = bins, rule = 1)$y
  list(case = q$case, y = q$y, d = dd, xp = up, xs = us) }
res <- map_recordings(seq_len(nrow(qc)), one, cores = cores, qc = qc, bins = bins); res <- res[!vapply(res, function(x) is.null(x) || is_err(x), NA)]
D <- do.call(rbind, lapply(res, `[[`, "d")); Y <- as.integer(vapply(res, `[[`, 0, "y")); cases <- as.integer(vapply(res, `[[`, 0, "case")); log_msg("%d segments processed (%d with the outcome)", length(res), sum(Y == 1))
curve <- function(M, B = 300L) { med <- apply(M, 2, median, na.rm = TRUE); q1 <- apply(M, 2, quantile, 0.25, na.rm = TRUE); q3 <- apply(M, 2, quantile, 0.75, na.rm = TRUE)
  bt <- with_seed(seed, replicate(B, apply(M[sample.int(nrow(M), replace = TRUE), , drop = FALSE], 2, median, na.rm = TRUE))); data.table(t = bins, median = med, q1 = q1, q3 = q3, lo = apply(bt, 1, quantile, 0.025, na.rm = TRUE), hi = apply(bt, 1, quantile, 0.975, na.rm = TRUE), n = colSums(is.finite(M))) }
curves <- rbindlist(list(cbind(curve(D[Y == 0, , drop = FALSE]), group = "without the outcome"), cbind(curve(D[Y == 1, , drop = FALSE]), group = "with the outcome")))
# by speed of return as well (the descriptor of step 06): quick (Trec of 30 s or less), intermediate, no return within the horizon (540 s)
tr <- qc$trec_incision[match(cases, qc$case)]; cls <- cut(tr, c(-Inf, 30, 539, Inf), labels = c("returned within 30 s", "returned within 540 s", "no return within 540 s"))
curves_trec <- rbindlist(lapply(levels(cls), function(l) if (sum(cls == l) >= 20) cbind(curve(D[cls == l, , drop = FALSE]), group = l, n_segments = sum(cls == l))))
shares <- data.table(group = c("without the outcome", "with the outcome"), n = c(sum(Y == 0), sum(Y == 1)), trec_median = c(median(tr[Y == 0]), median(tr[Y == 1])), no_return_share = c(mean(tr[Y == 0] >= 540), mean(tr[Y == 1] >= 540)))
cat("\nMedian distance (stationary SD) at selected times after the incision:\n"); print(dcast(curves[t %in% c(0, 60, 150, 300, 450, 600, 900)], t ~ group, value.var = "median")[, lapply(.SD, function(x) round(x, 2))]); print(shares)
# two example traces (kept in results/, git-ignored): in each of the two extreme classes of the return (Trec of 30 s or less; no return within the 540-s horizon) the patient whose distance curve is closest, on average, to the median curve of that class
dm <- qc$dmax_incision[match(cases, qc$case)]; typical <- function(idx) { med <- apply(D[idx, , drop = FALSE], 2, median, na.rm = TRUE); dev <- apply(D[idx, , drop = FALSE], 1, function(r) mean(abs(r - med)[bins >= -300], na.rm = TRUE)); idx[which.min(dev)] }
fast <- typical(which(tr <= 30)); slow <- typical(which(tr >= 540))
examples <- lapply(list(`quick return` = fast, `no return` = slow), function(i) if (length(i) == 0L || is.na(i)) NULL else data.table(t = bins, xp = res[[i]]$xp, xs = res[[i]]$xs, d = res[[i]]$d, trec = tr[i], dmax = dm[i]))
write_result(list(curves = curves, curves_trec = curves_trec, shares = shares, n = length(res), n_events = sum(Y == 1), examples = examples), "state_trajectories", cfg); log_msg("written results/state_trajectories.rds")
