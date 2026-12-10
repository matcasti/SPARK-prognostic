# ==============================================================================
# R/signals/hrv.R -- conventional heart-rate variability (G1, the comparators SPARK has to add to), computed from the same NN intervals and the same 10-minute blocks as SPARK.
#   hrv_time()        mean heart rate, SDNN, RMSSD, pNN50 (successive differences only between intervals that follow each other in time: a dropped ectopic interval breaks the pair)
#   lomb_bands()      LF (0.04-0.15 Hz), HF (0.15-0.40 Hz) power and LF/HF from a Lomb-Scargle periodogram (uneven times; Task Force bands), power scaled so that the total equals the variance
#   dfa_alpha1()      detrended fluctuation analysis, short-term exponent over box sizes 4-16 beats
#   sample_entropy()  SampEn(m = 2, r = 0.2 SD)
#   hrv_block()       all of them for one block; hrv_recording() for every valid block of a recording
# ==============================================================================
hrv_time <- function(time, rr) {
  succ <- abs(diff(time) - rr[-1]) < 0.005; d <- diff(rr)[succ]
  c(mean_hr = 60 / mean(rr), sdnn_ms = 1000 * sd(rr), rmssd_ms = if (length(d)) 1000 * sqrt(mean(d^2)) else NA_real_, pnn50 = if (length(d)) 100 * mean(abs(d) > 0.05) else NA_real_) }

lomb_bands <- function(time, rr, lf = c(0.04, 0.15), hf = c(0.15, 0.40), nf = 300L) {
  y <- (rr - mean(rr)) * 1000; f <- seq(0.005, 0.5, length.out = nf); w <- 2 * pi * f; N <- length(time)
  tau <- atan2(colSums(sin(outer(time, 2 * w))), colSums(cos(outer(time, 2 * w)))) / (2 * w)                    # all frequencies at once (matrices time x frequency)
  ph <- outer(time, w) - matrix(w * tau, N, nf, byrow = TRUE); c_ <- cos(ph); s_ <- sin(ph)
  P <- 0.5 * (colSums(y * c_)^2 / colSums(c_^2) + colSums(y * s_)^2 / colSums(s_^2))
  df <- f[2] - f[1]; P <- P * var(y) / (sum(P) * df)                                      # ms^2 / Hz with the 0.005-0.5 Hz total equal to the variance
  pl <- sum(P[f >= lf[1] & f < lf[2]]) * df; ph_ <- sum(P[f >= hf[1] & f <= hf[2]]) * df; c(lf_ms2 = pl, hf_ms2 = ph_, lf_hf = pl / ph_) }

dfa_alpha1 <- function(rr, boxes = 4:16) {
  y <- cumsum(rr - mean(rr)); N <- length(y); if (N < 2 * max(boxes)) return(NA_real_)
  Fn <- vapply(boxes, function(n) { k <- N %/% n; Y <- matrix(y[seq_len(k * n)], n, k); x <- cbind(1, seq_len(n)); M <- diag(n) - x %*% solve(crossprod(x), t(x)); mean((M %*% Y)^2) }, numeric(1))   # detrending of all boxes of one size at once
  unname(coef(lm(log(sqrt(Fn)) ~ log(boxes)))[2]) }

sample_entropy <- function(rr, m = 2L, r_sd = 0.2) {
  x <- as.numeric(rr); N <- length(x); r <- r_sd * sd(x); if (N < 20 || r <= 0) return(NA_real_)
  count <- function(mm) sum(dist(embed(x, mm), method = "maximum") <= r)                                      # matching pairs (i < j) of templates of length mm, Chebyshev distance, in compiled code
  B <- count(m); A <- count(m + 1L); if (B == 0 || A == 0) return(NA_real_); -log(A / B) }

safe <- function(expr, nm) tryCatch(expr, error = function(e) setNames(rep(NA_real_, length(nm)), nm))      # a degenerate block (constant segment, zero fluctuation) gives NA for that measure, not a failed recording
hrv_block <- function(time, rr) c(safe(hrv_time(time, rr), c("mean_hr", "sdnn_ms", "rmssd_ms", "pnn50")), safe(lomb_bands(time, rr), c("lf_ms2", "hf_ms2", "lf_hf")), dfa_alpha1 = safe(dfa_alpha1(rr), "x")[[1]], sampen = safe(sample_entropy(rr), "x")[[1]])

#' @return one row per valid block (patient, block, t_start and the nine G1 measures) plus the 24-h-style SDNN of all NN intervals of the window.
hrv_recording <- function(id, file, hours = 24, cfg_all = cfg) {
  rec <- fread(file, select = c("time", "rri")); t0 <- max(rec$time) + 1e-6; w0 <- max(t0 - hours * 3600, 0); bl <- cfg_all$windows$block_min * 60
  rec <- rec[time >= w0 & time < t0]; rec[, block := floor((time - w0) / bl)]
  out <- rec[, { ok <- .N >= cfg_all$features$spark$block$min_nn & min(1, sum(rri) / bl) >= cfg_all$cohort$min_valid_frac; if (ok) as.list(hrv_block(time, rri)) else NULL }, by = block]
  if (nrow(out)) out[, `:=`(patient = id, t_start = w0 + block * bl, sdnn_window_ms = 1000 * sd(rec$rri))]; out[] }
