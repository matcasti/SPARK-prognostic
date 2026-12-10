# ==============================================================================
# R/features/state_events.R -- G4: STATE descriptors of the response to a timed perturbation, from an RR segment with the clock preserved (pipeline step 06; VitalDB incision and emergence).
#   state_event_descriptors()   rest-only SPARK fit (scale and time constants), full-segment fit (states), draws-based descriptors Dmax, Trec, Preturn (R/features/state_descriptors.R), one row
#   state_patient_features()    the G4 columns of a case from its incision and emergence rows: dmax_incision, trec_incision (capped at the horizon when no return), preturn_incision, dmax_emergence
# The scale of the descriptors comes from a fit to the REST window alone, never from the full fit (6-7 times inflated under strong perturbations); Dmax is in stationary SDs and is attenuated
# (about 0.8 of the true value), Trec is overestimated by about 30 s in strong perturbations (known biases of STATE). Emergence has no follow-up (the time origin is the end of anaesthesia): only Dmax is defined there.
# G4 is never imputed: a case without a usable segment has no G4 and takes part only in the M0-M3 analysis.
# ==============================================================================
state_event_descriptors <- function(file, rest, pert, H = 600, hold = 15, n_draw = 30, seed = 1L) {
  rec <- fread(file, select = c("time", "rri")); dy <- rec$rri; tt <- rec$time
  r_idx <- tt >= rest[1] & tt < rest[2]; if (sum(r_idx) < 200 || length(dy) < 300) return(data.table(ok = FALSE, reason = "too few intervals"))
  sr <- prepare_series(dy[r_idx]); fr <- fit_variant(sr, model_spec("M3"), full = FALSE); if (!isTRUE(fr$ok)) return(data.table(ok = FALSE, reason = "rest fit failed"))
  sf <- prepare_series(dy); ff <- fit_variant(sf, model_spec("M3")); if (!isTRUE(ff$ok)) return(data.table(ok = FALSE, reason = "full fit failed"))
  V <- c(sr$priors$energy_ratio * fr$sig2, fr$sig2); tau <- c(fr$tau_p, fr$tau_s); g <- to_grid1(tt, ff$X_p, ff$X_s, ff$X_p_var, ff$X_s_var)
  m <- descr_draws(g, rest, pert, V, tau, n_draw = n_draw, H = H, hold = hold, seed = seed); if (is.null(m)) return(data.table(ok = FALSE, reason = "rest window too short on the grid"))
  follow <- m[1, "follow_s"]; trec <- m[, "Trec"]; ret <- if (follow >= H) mean(is.finite(trec) & trec <= H) else NA_real_
  trec_cap <- if (follow >= H) { x <- ifelse(is.finite(trec) & trec <= H, trec, H); median(x) } else NA_real_
  data.table(ok = TRUE, reason = "ok", dmax = median(m[, "Dmax"], na.rm = TRUE), trec_capped = trec_cap, preturn = ret, follow_s = follow, rest_fit_converged = fr$conv == 0, tau_p_rest = fr$tau_p, tau_s_rest = fr$tau_s)
}

state_patient_features <- function(incision = NULL, emergence = NULL) {
  g <- function(d, col) if (!is.null(d) && isTRUE(d$ok[1])) d[[col]][1] else NA_real_
  data.table(dmax_incision = g(incision, "dmax"), trec_incision = g(incision, "trec_capped"), preturn_incision = g(incision, "preturn"), dmax_emergence = g(emergence, "dmax")) }
