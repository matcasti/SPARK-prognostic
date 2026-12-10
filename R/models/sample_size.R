# ==============================================================================
# R/models/sample_size.R -- minimum sample size for a binary-outcome prediction model (Riley et al., BMJ 2020), through the pmsampsize package, for the nested models M0..M5.
#   riley_table()   per nested model and anticipated C statistic: the sample size and events required (the largest of the three criteria), and what the dataset has (events per parameter)
# Computed on the counts of the analysis set BEFORE any outcome-feature relation is examined. The elastic-net penalty lowers the risk of overfitting but these numbers still tell how many candidate parameters the data can carry.
# ==============================================================================
riley_table <- function(n_available, events_available, candidates, nested, cstats = c(0.70, 0.75, 0.80)) {
  prev <- events_available / n_available; params <- vapply(nested, function(g) sum(candidates[g]), numeric(1))
  rows <- lapply(names(params), function(m) rbindlist(lapply(cstats, function(cs) {
    r <- tryCatch(suppressMessages(pmsampsize::pmsampsize(type = "b", cstatistic = cs, parameters = params[[m]], prevalence = prev)), error = function(e) NULL)
    data.table(model = m, parameters = params[[m]], cstat = cs, n_required = if (is.null(r)) NA_real_ else r$sample_size, events_required = if (is.null(r)) NA_real_ else r$events, n_available = n_available, events_available = events_available,
               epp_available = events_available / params[[m]], enough = !is.null(r) && n_available >= r$sample_size) })))
  rbindlist(rows) }
