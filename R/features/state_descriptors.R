# Adapted from the SPARK-model project (experiments/state_descriptors/lib.R); development continues here.
# Validation and caveats (scale from a rest-only refit; Dmax attenuated; Trec +30 s in strong perturbations): described in the SPARK-model project.
# ==============================================================================
# R/features/state_descriptors.R -- the grid helpers of the SPARK states and the perturbation-response descriptors of STATE (Castillo-Aguilar et al. 2026,
# bioRxiv 10.64898/2026.11.02.763675, section 3.3), computed on the latent states of production M3.
#   to_grid1(), bin_states()   the beat-wise states on a 1-s grid, and averaged on a coarser grid (the binned states stored by step 03)
#   dist_of()                  whitened, smoothed distance of the two drives from the rest centre
#   descr_draws()              Dmax, Trec, Preturn and d_H on paths drawn from the filter's posterior (used by R/features/state_events.R)
#
# State A_t = (x_p, x_s); rest region = a disc around the rest mean in whitened coordinates (each drive divided by its stationary SD, sqrt(V_p), sqrt(V_s), from a SPARK fit to
# the rest window); distance d_t = Euclidean norm. Descriptors, all fixed BEFORE looking at a recording (STATE rule: delta, H and the dwell time are part of the definition):
#   Dmax      maximum distance inside the perturbation window
#   Trec      first delay after the end of the perturbation at which d stays <= delta for `hold` seconds (NA = not within the follow-up)
#   Preturn   Trec <= H (NA when the follow-up is shorter than H and there was no return before it)
#   d_H       distance at the horizon (mean over the last `hold` s before t_end + H)
# Paths are drawn from the filter's marginal posterior N(x_t, v_t) with AR(1) errors (rho = exp(-dt / tau) of each drive, an approximation: the joint filtering law is not stored);
# delta = sqrt(-2 ln 0.001) = 3.717, the exact 0.999 quantile of the stationary distance of the two independent OU drives (chi-square 2).
# ==============================================================================
suppressMessages(library(data.table))
DELTA_MODEL <- sqrt(-2 * log(0.001))                                              # 3.717: 0.999 quantile of the stationary distance of two independent OU drives

ma <- function(x, k) if (k <= 1) x else { y <- as.numeric(stats::filter(x, rep(1 / k, k), sides = 2)); ifelse(is.na(y), x, y) }

#' Resample the beat-wise states onto a 1-s grid (columns t, xp, xs, vp, vs).
to_grid1 <- function(t, xp, xs, vp, vs) { g <- seq(ceiling(t[1]), floor(t[length(t)])); f <- function(z) approx(t, z, xout = g, rule = 2)$y; data.table(t = g, xp = f(xp), xs = f(xs), vp = f(vp), vs = f(vs)) }

#' Average the beat-wise states on a regular grid (`by` seconds). The variance of a bin is the mean of the filter variances (the errors within a few seconds are strongly correlated).
bin_states <- function(t, xp, xs, vp, vs, by = 5) { b <- floor((t - min(t)) / by)
  d <- data.table(b, t, xp, xs, vp, vs)[, .(t = mean(t), y1 = mean(xp), y2 = mean(xs), v1 = mean(vp), v2 = mean(vs), n = .N), by = b][n >= 2]; d[, .(t, y1, y2, v1, v2)] }

first_hold <- function(inside, hold) { r <- rle(inside); e <- cumsum(r$lengths); s <- e - r$lengths + 1; j <- which(r$values & r$lengths >= hold)[1]; if (is.na(j)) NA_integer_ else s[j] }

#' Descriptors of one distance series d(t) on the grid `tg`. win_pert = c(start, end) of the perturbation; H horizon (s); hold dwell time (s).
descr_d <- function(tg, d, win_pert, H, hold, delta, rest_mask = NULL) {
  t_end <- win_pert[2]; inpert <- tg >= win_pert[1] & tg <= t_end; after <- tg >= t_end; L <- max(tg) - t_end
  i <- first_hold(d[after] <= delta, hold); trec <- if (is.na(i)) NA_real_ else tg[after][i] - t_end
  ret <- if (!is.na(trec) && trec <= H) 1 else if (L >= H) 0 else NA_real_
  dh <- if (L >= H) mean(d[tg > t_end + H - hold & tg <= t_end + H]) else NA_real_
  c(Dmax = max(d[inpert]), Trec = trec, Preturn = ret, d_H = dh, follow_s = L, rest_exceed = if (is.null(rest_mask)) NA_real_ else mean(d[rest_mask] > delta)) }

#' Whitened, smoothed distance from the rest centre. u, v: coordinates already centred and scaled.
dist_of <- function(u, v, smooth_s = 5) sqrt(ma(u, smooth_s)^2 + ma(v, smooth_s)^2)

#' Rest-window variance of the TRUE state: variance of the filtered mean plus the mean estimation variance (law of total variance), per drive.
rest_V <- function(g, r) c(var(g$xp[r]) + mean(g$vp[r]), var(g$xs[r]) + mean(g$vs[r]))

#' Draws-based descriptors. V = c(V_p, V_s) stationary variances (Hz^2), tau = c(tau_p, tau_s) (s). Returns the per-draw matrix of descriptors.
descr_draws <- function(g, rest, pert, V, tau, n_draw = 100, H = 300, hold = 15, smooth_s = 5, delta = DELTA_MODEL, seed = 1) {
  r <- g$t >= rest[1] & g$t < rest[2]; if (sum(r) < 30) return(NULL); set.seed(seed); n <- nrow(g); cp <- mean(g$xp[r]); cs <- mean(g$xs[r])
  if (is.null(V)) V <- rest_V(g, r)                                              # scale from the rest window alone (law of total variance), independent of the perturbation
  ar1 <- function(rho) { z <- rnorm(n); w <- sqrt(1 - rho^2) * z; w[1] <- z[1]; as.numeric(stats::filter(w, rho, method = "recursive")) }   # unit-variance AR(1)
  rp <- exp(-1 / tau[1]); rs <- exp(-1 / tau[2])
  out <- t(vapply(seq_len(n_draw), function(k) { u <- (g$xp + sqrt(g$vp) * ar1(rp) - cp) / sqrt(V[1]); v <- (g$xs + sqrt(g$vs) * ar1(rs) - cs) / sqrt(V[2])
    descr_d(g$t, dist_of(u, v, smooth_s), pert, H, hold, delta, r) }, numeric(6)))
  out }
