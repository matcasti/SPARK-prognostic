# ==============================================================================
# R/signals/windows.R -- leakage-safe time windows. Every prediction has a time origin t0: features come from [t0 - feature_h, t0), the outcome occurs after t0.
#   feature_window()    logical mask of the samples inside the feature window
#   valid_fraction()    share of the window covered by usable RR (beats whose gap to the previous beat is plausible)
#   assert_no_leakage() stops when a feature window ends after t0 or the outcome is not after t0
# Times are in seconds from a common origin of the patient (admission or recording start); durations of windows in hours.
# ==============================================================================
feature_window <- function(t, t0, hours) t >= t0 - hours * 3600 & t < t0

#' Share of [t0 - hours, t0) covered by RR intervals within `rr_range` (s): the sum of the usable intervals over the window length.
valid_fraction <- function(t, rr, t0, hours, rr_range = c(0.25, 2.5)) {
  w <- feature_window(t, t0, hours); if (!any(w)) return(0)
  min(1, sum(rr[w][rr[w] >= rr_range[1] & rr[w] <= rr_range[2]]) / (hours * 3600))
}

#' Guards used by the assembly step: `feature_end` is the last time used by any feature of the row, `outcome_time` the time of the outcome (NA/Inf if it did not occur).
assert_no_leakage <- function(feature_end, t0, outcome_time) {
  if (any(feature_end > t0, na.rm = TRUE)) stop("Leakage: a feature uses data recorded after the time origin t0.", call. = FALSE)
  if (any(is.finite(outcome_time) & outcome_time <= t0)) stop("The outcome occurred at or before t0: those patients must be excluded, not predicted.", call. = FALSE)
  invisible(TRUE)
}
