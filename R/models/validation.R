# ==============================================================================
# R/models/validation.R -- validation design. The unit of splitting is the patient: all rows (landmarks, windows) of a patient are always in the same fold.
#   grouped_folds()     repeated k-fold assignment by patient, stratified on whether the patient ever has the outcome
#   dataset_splits()    leave-one-dataset-out (external validation): the train / test partitions by dataset label
#   nested_feature_sets()  the feature columns of each nested model M0..M5 from cfg$models$nested and the group of every column
# ==============================================================================
#' Rows of `data` get a fold (1..k) for each of `repeats` repetitions: returns an integer matrix (rows x repeats). `y`: outcome per row.
grouped_folds <- function(patient, y, k = 5L, repeats = 1L, seed = 1L) {
  pid <- unique(patient); ever <- tapply(y, patient, max)[as.character(pid)]
  out <- matrix(NA_integer_, length(patient), repeats)
  for (r in seq_len(repeats)) { f <- integer(length(pid))
    f <- with_seed(seed + r, { for (cls in unique(ever)) { i <- which(ever == cls); f[i] <- sample(rep_len(seq_len(k), length(i))) }; f })
    out[, r] <- f[match(patient, pid)] }
  out }

dataset_splits <- function(dataset) lapply(setNames(unique(dataset), unique(dataset)), function(d) list(train = which(dataset != d), test = which(dataset == d)))

#' Columns of each nested model. `groups`: named vector column -> feature group (G0..G4).
nested_feature_sets <- function(groups, nested) lapply(nested, function(g) names(groups)[groups %in% g])
