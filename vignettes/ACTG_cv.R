# ================================================================
# ACTG 175 | DRF / DSF subgroup stability | LSF Linux server
# 200 repeated 10-fold CV; two analyses on the SAME fitted models:
#   (1) with_threshold:     min p_leaf < 0.016
#   (2) without_threshold:  no p_leaf significance cutoff
# In both, by default, the candidate leaf must have training HR < 1,
# as in the previous Study 309 CV script.
#
# Reference (NOT training target): cd40 < 372 & age >= 34.
# All holdout predictions are made from training-only profiles.
# Each fold saves metadata + predictions, including empty subgroups.
# Parallelization: independent REPEATS are assigned to forked workers,
# one repeat per process, each running 10 folds sequentially.
# Technical errors are recorded, NOT misclassified as no subgroup.
# ================================================================

# ------------------ 1. SETTINGS ------------------
# MD Anderson LSF filesystem paths. Place this script and helper in code_drf.
project_dir <- "/rsrch5/home/biostatistics/xli36/code_drf"
results_root <- "/rsrch5/home/biostatistics/xli36/DRF"
helper_candidates <- c(
  file.path(project_dir, "DSF_profile_functions.R"),
  file.path(project_dir, "code", "DSF_profile_functions.R"),
  file.path(results_root, "DSF_profile_functions.R")
)
helper_path <- helper_candidates[file.exists(helper_candidates)][1]

# CV_TEST=1 runs one fold of one repeat to a SEPARATE test folder.
cv_test <- identical(Sys.getenv("CV_TEST", unset = "0"), "1")
n_repeat <- if (cv_test) 1L else 200L
n_fold <- 10L
folds_to_run <- if (cv_test) 1L else seq_len(n_fold)
p_star <- 0.016
require_HR_below_1 <- TRUE        # Same benefit-leaf convention as Study 309
exclude_repeated_vars <- FALSE   # Set TRUE only if calibration used this constraint
stop_on_error <- cv_test         # Fail fast in smoke test; persist failed-fold status in production
save_fold_detail_rds <- FALSE    # TRUE saves selected trees / candidate p-values

ntree <- 500L
mtry_list <- c(6L, 7L)
nsplit <- 20L
nodesize <- 150L
nodedepth <- c(3L, 4L)
den_util <- 3.5
weight_util <- 50                # passed to rfsrc as 0.5
mini_leaf <- 50L                 # custom5 forest split constraint
profile_min_leaf <- 150L        # tree_fit() constraint in the ACTG175 code

# IMPORTANT: Your original for(k in 0:1) overwrote membership_list[[flag]]
# for k=0 with k=1. Hence only the LAST seed, -(1 + 1) = -2,
# actually entered the proximity matrix. Preserve that effective setting.
seed_list <- 2L                  # use 1:2 ONLY if calibration is also recomputed

# Fixed server result folder. Successful folds are reused on restart.
output_dir <- file.path(results_root,
  if (cv_test) "ACTG175_CV_TEST_p0016" else "ACTG175_CV_200x10_p0016")

# Per-process BLAS/OpenMP threads should be set to 1 in the LSF script.
# Avoid rerunning this script simultaneously in multiple independent jobs
# that write to the SAME output_dir.

# ------------------ 2. PACKAGES / HELPERS ------------------
suppressPackageStartupMessages({
  library(BART)
  library(survival)
  library(denseRFSRC)            # custom version implementing splitrule='custom5'
  library(kernlab)
})
if (is.na(helper_path)) stop("Cannot find DSF_profile_functions.R. Put it in: ", project_dir)
source(helper_path, encoding = "UTF-8")
if (!exists("tree_fit", mode = "function") ||
    !exists("predict_path", mode = "function")) {
  stop("DSF_profile_functions.R must define tree_fit() and predict_path().")
}
if (!requireNamespace("rpart", quietly = TRUE)) stop("Need rpart package.")
if (!requireNamespace("treeClust", quietly = TRUE)) stop("Need treeClust package.")
if (exclude_repeated_vars && !exists("has_repeated_vars", mode = "function")) {
  stop("exclude_repeated_vars=TRUE but has_repeated_vars() is unavailable.")
}
stopifnot(n_repeat >= 1L, n_fold == 10L,
          length(folds_to_run) > 0L,
          all(folds_to_run %in% seq_len(n_fold)),
          !anyDuplicated(folds_to_run),
          is.finite(p_star), p_star > 0, p_star < 1)

# ------------------ 3. ACTG175 DATA ------------------
data("ACTG175", package = "BART")
dat <- as.data.frame(ACTG175)
dat$source_row <- seq_len(nrow(dat))
dat <- dat[dat$arms %in% c(1, 3), , drop = FALSE]
dat$arms <- ifelse(dat$arms == 3, 0L, 1L)  # exact original coding

x_name <- c("age", "wtkg", "hemo", "homo", "karnof", "preanti",
            "race", "gender", "symptom", "cd40")
required <- c("days", "cens", "arms", x_name)
if (!all(required %in% names(dat))) {
  stop("ACTG175 is missing: ", paste(setdiff(required, names(dat)), collapse = ", "))
}
n_before <- nrow(dat)
dat <- dat[stats::complete.cases(dat[, required]), , drop = FALSE]
if (nrow(dat) != n_before) {
  warning(n_before - nrow(dat), " cases excluded due to missing variables.")
}
if (!all(dat$arms %in% 0:1) || !all(dat$cens %in% 0:1)) {
  stop("arms and cens must be coded 0/1; confirm cens=1 denotes an event.")
}
if (any(!is.finite(dat$days)) || any(dat$days < 0)) stop("Invalid days.")
if (any(!is.finite(dat$cd40)) || any(!is.finite(dat$age))) stop("Invalid covariates.")
dat$id <- seq_len(nrow(dat))
rownames(dat) <- as.character(dat$id)

# IMPORTANT: This full-sample rule is used for EVALUATION ONLY.
dat$reference_H <- (dat$cd40 < 372 & dat$age >= 34)
cat("ACTG175 n=", nrow(dat), " | reference H=", sum(dat$reference_H),
    " | H^c=", sum(!dat$reference_H), "\n", sep = "")
print(table(arms = dat$arms, reference_H = dat$reference_H))

para_list <- expand.grid(mtry = mtry_list,
                         ntree = ntree,
                         nodesize = nodesize,
                         nodedepth = nodedepth,
                         nsplit = nsplit,
                         den_util = den_util,
                         weight_util = weight_util)
surv_formula <- stats::as.formula(
  "Surv(days, cens) ~ age + wtkg + hemo + homo + karnof + preanti + race + gender + symptom + cd40"
)

settings <- list(n_repeat = n_repeat, n_fold = n_fold,
                 folds_to_run = folds_to_run, p_star = p_star,
                 require_HR_below_1 = require_HR_below_1,
                 exclude_repeated_vars = exclude_repeated_vars,
                 para_list = para_list, seed_list = seed_list,
                 mini_leaf = mini_leaf, profile_min_leaf = profile_min_leaf,
                 reference_rule = "cd40 < 372 & age >= 34",
                 dataset_n = nrow(dat), dataset_id = dat$source_row,
                 helper_md5 = unname(tools::md5sum(helper_path)),
                 BART_version = as.character(utils::packageVersion("BART")),
                 denseRFSRC_version = as.character(utils::packageVersion("denseRFSRC")))

for (d in c(output_dir, file.path(output_dir, "fold_results"),
            file.path(output_dir, "fold_predictions"),
            file.path(output_dir, "repeat_results"))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
if (save_fold_detail_rds) {
  dir.create(file.path(output_dir, "fold_details"), showWarnings = FALSE)
}
settings_path <- file.path(output_dir, "settings.rds")
if (file.exists(settings_path)) {
  if (!identical(readRDS(settings_path), settings)) {
    stop("Existing output folder contains different settings. Rename output_dir ",
         "or restore the original settings to avoid mixing CV runs.")
  }
} else {
  saveRDS(settings, settings_path)
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
}

# ------------------ 4. UTILITIES ------------------
calculate_metrics <- function(reference, prediction) {
  stopifnot(length(reference) == length(prediction),
            is.logical(reference), is.logical(prediction),
            !anyNA(reference), !anyNA(prediction))
  TP <- sum(reference & prediction)
  FP <- sum(!reference & prediction)
  TN <- sum(!reference & !prediction)
  FN <- sum(reference & !prediction)
  c(TP = TP, FP = FP, TN = TN, FN = FN,
    sensitivity = if (TP + FN > 0) TP / (TP + FN) else NA_real_,
    PPV = if (TP + FP > 0) TP / (TP + FP) else NA_real_,
    specificity = if (TN + FP > 0) TN / (TN + FP) else NA_real_,
    NPV = if (TN + FN > 0) TN / (TN + FN) else NA_real_,
    accuracy = mean(reference == prediction),
    Jaccard = if (TP + FP + FN > 0) TP / (TP + FP + FN) else NA_real_)
}

# Fallback identical-terminal-node proximity, ONLY if package helper absent.
all_proximity_fallback <- function(membership) {
  n <- nrow(membership)
  sim <- matrix(0, n, n)
  for (t in seq_len(ncol(membership))) {
    leaf_groups <- split(seq_len(n), membership[, t])
    for (ids in leaf_groups) sim[ids, ids] <- sim[ids, ids] + 1
  }
  sim / ncol(membership)
}

interaction_pvalue <- function(x) {
  # LRT of interaction only: Surv ~ arms + leaf vs Surv ~ arms * leaf.
  # Coefficients must be estimable; reject degenerate fits, not a whole fold.
  tryCatch({
    x$leaf <- droplevels(factor(x$leaf))
    if (nlevels(x$leaf) < 2L) return(NA_real_)
    m0 <- survival::coxph(Surv(days, cens) ~ arms + leaf,
                          data = x, singular.ok = FALSE)
    m1 <- survival::coxph(Surv(days, cens) ~ arms * leaf,
                          data = x, singular.ok = FALSE)
    if (any(!is.finite(stats::coef(m0))) ||
        any(!is.finite(stats::coef(m1)))) return(NA_real_)
    a <- stats::anova(m0, m1)
    p <- as.numeric(a[[4L]][2L])
    if (length(p) != 1L || !is.finite(p) || p < 0 || p > 1) NA_real_ else p
  }, warning = function(w) NA_real_, error = function(e) NA_real_)
}

leaf_hr <- function(x, level) {
  z <- x[as.character(x$leaf) == level, , drop = FALSE]
  if (length(unique(z$arms)) < 2L || sum(z$cens) == 0L) return(NA_real_)
  tryCatch({
    fit <- survival::coxph(Surv(days, cens) ~ arms, data = z,
                           singular.ok = FALSE)
    hr <- unname(exp(stats::coef(fit)["arms"]))
    if (length(hr) != 1L || !is.finite(hr) || hr <= 0) NA_real_ else hr
  }, warning = function(w) NA_real_, error = function(e) NA_real_)
}

extract_leaf_rule <- function(tree, train_data, leaf) {
  tryCatch({
    idx <- which(as.character(train_data$leaf) == leaf)[1L]
    if (length(tree$where) != nrow(train_data)) return(NA_character_)
    frame_row <- as.integer(tree$where[idx])
    node <- as.numeric(rownames(tree$frame)[frame_row])
    path <- rpart::path.rpart(tree, nodes = node,
                              pretty = 0, print.it = FALSE)[[1L]]
    paste(path[path != "root"], collapse = " & ")
  }, error = function(e) NA_character_)
}

# Empty prediction is a LEGITIMATE no-subgroup outcome.
# PPV is mathematically undefined (0/0), and is retained as NA, not 0.
make_empty_predictions <- function(test_data, repeat_id, fold) {
  data.frame(repeat_id = repeat_id, fold = fold,
             id = test_data$id, source_row = test_data$source_row,
             cd40 = test_data$cd40, age = test_data$age,
             reference_H = test_data$reference_H,
             predicted_leaf = NA_character_,
             pred_without_threshold = FALSE,
             pred_with_threshold = FALSE,
             stringsAsFactors = FALSE)
}

make_fold_row <- function(repeat_id, fold, n_train, n_test) {
  result <- data.frame(repeat_id = repeat_id, fold = fold,
                       status = "running", error = "",
                       n_train = n_train, n_test = n_test,
                       p_star = p_star, n_trees = NA_integer_,
                       n_candidates = 0L, n_valid_candidates = 0L,
                       min_interaction_p = NA_real_,
                       n_clusters = NA_integer_, profile_id = NA_integer_,
                       selected_variables = "", candidate_leaf = "",
                       candidate_rule = "", candidate_HR_train = NA_real_,
                       HR_below_1 = NA,
                       pass_p_threshold = FALSE,
                       eligible_HR = FALSE,
                       n_pred_without_threshold = 0L,
                       n_pred_with_threshold = 0L,
                       raw_train_equals_reference = FALSE,
                       elapsed_seconds = NA_real_,
                       stringsAsFactors = FALSE)
  # Allocate both modes so failed folds also have an explicit row.
  for (mode in c("without_threshold", "with_threshold")) {
    for (field in names(calculate_metrics(c(TRUE, FALSE), c(FALSE, FALSE)))) {
      result[[paste0(mode, "_", field)]] <- NA_real_
    }
  }
  result
}

fill_metrics <- function(row, predictions) {
  for (mode in c("without_threshold", "with_threshold")) {
    col <- paste0("pred_", mode)
    m <- calculate_metrics(as.logical(predictions$reference_H),
                           as.logical(predictions[[col]]))
    for (field in names(m)) row[[paste0(mode, "_", field)]] <- unname(m[field])
  }
  row$n_pred_without_threshold <- sum(predictions$pred_without_threshold)
  row$n_pred_with_threshold <- sum(predictions$pred_with_threshold)
  row
}

# ------------------ 5. TRAIN ONE FOLD ------------------
run_one_fold <- function(train_data, test_data, repeat_id, fold) {
  row <- make_fold_row(repeat_id, fold, nrow(train_data), nrow(test_data))
  pred <- make_empty_predictions(test_data, repeat_id, fold)

  # A. Forest fitting, training observations ONLY.
  membership_list <- list()
  flag <- 0L
  for (para_id in seq_len(nrow(para_list))) {
    para <- para_list[para_id, ]
    for (rf_seed in seed_list) {
      fit <- denseRFSRC::rfsrc(
        formula = surv_formula,
        data = train_data[, c("days", "cens", x_name), drop = FALSE],
        ntree = para$ntree, nodesize = para$nodesize,
        nodedepth = para$nodedepth, seed = -as.integer(rf_seed),
        mtry = para$mtry, nsplit = para$nsplit,
        splitrule = "custom5", block.size = NULL,
        statistics = TRUE, xvar.wt = rep(1, length(x_name)),
        forest = TRUE, membership = TRUE,
        weight_util = para$weight_util / 100,
        den_util = para$den_util, treatment = train_data$arms,
        perf.type = "none", mini_leaf = mini_leaf)
      member <- as.matrix(fit$membership)
      if (nrow(member) != nrow(train_data) || ncol(member) == 0L ||
          anyNA(member)) {
        stop("Forest membership is invalid for parameter set ", para_id)
      }
      flag <- flag + 1L
      membership_list[[flag]] <- member
      rm(fit, member)
    }
  }
  membership <- do.call(cbind, membership_list)
  rm(membership_list)
  row$n_trees <- ncol(membership)

  # B. ALL proximity on training observations only.
  if (exists("rfsrc_compute_proximity", mode = "function")) {
    proximity <- as.matrix(rfsrc_compute_proximity(
      membership = membership, oob = "ALL")$proximity)
  } else {
    proximity <- all_proximity_fallback(membership)
  }
  rm(membership)
  if (!identical(dim(proximity), c(nrow(train_data), nrow(train_data))) ||
      any(!is.finite(proximity))) stop("Invalid training proximity matrix.")
  W_mat <- kernlab::as.kernelMatrix(proximity)
  rm(proximity)
  for (j in 2:5) {
    set.seed(1234 + j)
    train_data[[paste0("kmeans", j)]] <- factor(
      as.integer(kernlab::specc(W_mat, centers = j)))
  }
  rm(W_mat)

  # C. Search ALL valid candidate profiles, smallest interaction LRT p.
  best <- NULL
  smallest_p <- Inf
  candidate_table <- list()
  counter <- 0L
  for (j in 2:5) {
    profiles <- tree_fit(Y = train_data[[paste0("kmeans", j)]],
                         X = train_data[, x_name, drop = FALSE],
                         seed = 1234, maxdepth = 2,
                         min_leaf = profile_min_leaf)
    if (is.null(profiles) || length(profiles$trees) == 0L) next
    for (k in seq_along(profiles$trees)) {
      tree <- profiles$trees[[k]]
      if (exclude_repeated_vars && has_repeated_vars(tree)) next
      candidate_train <- predict_path(tree, newdata = train_data)
      if (!"leaf" %in% names(candidate_train) ||
          nrow(candidate_train) != nrow(train_data) ||
          anyNA(candidate_train$leaf)) next
      candidate_train$leaf <- droplevels(factor(candidate_train$leaf))
      p <- interaction_pvalue(candidate_train)
      counter <- counter + 1L
      candidate_table[[counter]] <- data.frame(n_clusters = j,
                                                profile_id = k, p_leaf = p)
      if (is.finite(p) && p < smallest_p) {
        smallest_p <- p
        best <- list(tree = tree, train_data = candidate_train,
                     p = p, j = j, k = k)
      }
    }
  }
  row$n_candidates <- counter
  if (counter) {
    candidates <- do.call(rbind, candidate_table)
    row$n_valid_candidates <- sum(is.finite(candidates$p_leaf))
  } else {
    candidates <- data.frame(n_clusters = integer(),
                             profile_id = integer(), p_leaf = double())
  }

  if (is.null(best)) {
    # No candidate could be estimated: BOTH modes return an empty subgroup.
    row$status <- "no_valid_profile"
    row <- fill_metrics(row, pred)
    if (save_fold_detail_rds) {
      saveRDS(list(candidates = candidates), file.path(output_dir, "fold_details",
        sprintf("repeat_%03d_fold_%02d.rds", repeat_id, fold)))
    }
    return(list(row = row, predictions = pred))
  }

  row$min_interaction_p <- best$p
  row$n_clusters <- best$j
  row$profile_id <- best$k
  row$selected_variables <- paste(sort(setdiff(
    unique(as.character(best$tree$frame$var)), "<leaf>")), collapse = ";")

  # D. Select leaf with smallest TRAINING HR. Never use reference_H or
  #    any holdout outcomes to select the candidate/profile/leaf.
  best_train <- best$train_data
  leaf_levels <- levels(best_train$leaf)
  hrs <- vapply(leaf_levels, function(leaf) leaf_hr(best_train, leaf), numeric(1))
  valid <- which(is.finite(hrs))
  if (length(valid) == 0L) {
    row$status <- "no_estimable_HR"
    row <- fill_metrics(row, pred)
    if (save_fold_detail_rds) {
      saveRDS(list(best_tree = best$tree, candidates = candidates,
                   leaf_HR = hrs), file.path(output_dir, "fold_details",
        sprintf("repeat_%03d_fold_%02d.rds", repeat_id, fold)))
    }
    return(list(row = row, predictions = pred))
  }

  best_idx <- valid[which.min(hrs[valid])]
  candidate_leaf <- leaf_levels[best_idx]
  candidate_hr <- unname(hrs[best_idx])
  row$candidate_leaf <- candidate_leaf
  row$candidate_HR_train <- candidate_hr
  row$candidate_rule <- extract_leaf_rule(best$tree, best_train, candidate_leaf)
  row$HR_below_1 <- candidate_hr < 1
  row$pass_p_threshold <- best$p < p_star
  row$eligible_HR <- !require_HR_below_1 || candidate_hr < 1

  # E. Holdout rules (do not use outcome/treatment/reference in predict_path).
  test_pred <- predict_path(best$tree,
                            newdata = test_data[, c("id", x_name), drop = FALSE])
  if (!"leaf" %in% names(test_pred) || nrow(test_pred) != nrow(test_data) ||
      anyNA(test_pred$leaf) ||
      !identical(as.integer(test_pred$id), as.integer(test_data$id))) {
    stop("Test leaf assignment or row order is invalid.")
  }
  test_leaf <- as.character(test_pred$leaf)
  if (!all(test_leaf %in% as.character(best_train$leaf))) {
    stop("Test and training leaf identifiers do not agree.")
  }
  pred$predicted_leaf <- test_leaf
  selected_candidate <- test_leaf == candidate_leaf
  pred$pred_without_threshold <- selected_candidate & row$eligible_HR
  pred$pred_with_threshold <- selected_candidate & row$eligible_HR & row$pass_p_threshold
  row$raw_train_equals_reference <- all(
    (as.character(best_train$leaf) == candidate_leaf & row$eligible_HR) ==
      train_data$reference_H)
  row$status <- "ok"
  row <- fill_metrics(row, pred)

  if (save_fold_detail_rds) {
    saveRDS(list(best_tree = best$tree, candidates = candidates,
                 candidate_leaf = candidate_leaf,
                 candidate_HR = candidate_hr,
                 candidate_rule = row$candidate_rule,
                 training_leaf_HR = hrs,
                 train_ids = train_data$id,
                 test_ids = test_data$id),
            file.path(output_dir, "fold_details",
              sprintf("repeat_%03d_fold_%02d.rds", repeat_id, fold)))
  }
  list(row = row, predictions = pred)
}

# ------------------ 6. AGGREGATION ------------------
read_csv_files <- function(paths) {
  if (!length(paths)) return(NULL)
  do.call(rbind, lapply(paths, function(p) read.csv(p, stringsAsFactors = FALSE)))
}

aggregate_one_repeat <- function(repeat_id, n_expected) {
  paths <- file.path(output_dir, "fold_predictions",
                     sprintf("repeat_%03d_fold_%02d.csv", repeat_id, 1:n_fold))
  meta_paths <- file.path(output_dir, "fold_results",
                          sprintf("repeat_%03d_fold_%02d.csv", repeat_id, 1:n_fold))
  if (!all(file.exists(paths)) || !all(file.exists(meta_paths))) return(NULL)
  meta <- read_csv_files(meta_paths)
  if (!all(meta$status %in% c("ok", "no_valid_profile", "no_estimable_HR"))) {
    return(NULL)  # technical failure; don't silently count it as a negative
  }
  preds <- read_csv_files(paths)
  if (nrow(preds) != n_expected || anyDuplicated(preds$id) ||
      !setequal(preds$id, seq_len(n_expected))) return(NULL)
  ans <- list()
  for (mode in c("without_threshold", "with_threshold")) {
    col <- paste0("pred_", mode)
    m <- calculate_metrics(as.logical(preds$reference_H), as.logical(preds[[col]]))
    ans[[mode]] <- data.frame(repeat_id = repeat_id, mode = mode,
                              n = n_expected,
                              n_predicted = sum(preds[[col]]),
                              n_folds_p_below_cutoff = sum(meta$pass_p_threshold),
                              n_folds_without_profile =
                                sum(meta$status == "no_valid_profile"),
                              n_folds_without_estimable_HR =
                                sum(meta$status == "no_estimable_HR"),
                              as.list(m), check.names = FALSE)
  }
  do.call(rbind, ans)
}

write_current_summaries <- function() {
  # Rebuild from saved files, so restarting never duplicates rows.
  meta_paths <- sort(list.files(file.path(output_dir, "fold_results"),
                                pattern = "^repeat_[0-9]{3}_fold_[0-9]{2}\\.csv$",
                                full.names = TRUE))
  if (length(meta_paths)) {
    all_meta <- read_csv_files(meta_paths)
    utils::write.csv(all_meta, file.path(output_dir, "all_fold_results.csv"),
                     row.names = FALSE)
    completed <- all_meta$status %in% c("ok", "no_valid_profile", "no_estimable_HR")
    if (any(completed)) {
      z <- all_meta[completed, , drop = FALSE]
      recovery_summary <- data.frame(
        n_completed_folds = nrow(z),
        n_technical_failures = sum(all_meta$status == "failed"),
        fraction_folds_HR_eligible = mean(z$eligible_HR, na.rm = TRUE),
        fraction_folds_significant_and_HR_eligible =
          mean(z$pass_p_threshold & z$eligible_HR, na.rm = TRUE),
        raw_exact_training_recovery_rate = mean(z$raw_train_equals_reference),
        thresholded_exact_training_recovery_rate =
          mean(z$raw_train_equals_reference & z$pass_p_threshold))
      utils::write.csv(recovery_summary,
                       file.path(output_dir, "recovery_summary.csv"),
                       row.names = FALSE)
    }
  }
  repeat_paths <- sort(list.files(file.path(output_dir, "repeat_results"),
                                  pattern = "^repeat_[0-9]{3}\\.csv$",
                                  full.names = TRUE))
  if (!length(repeat_paths)) return(invisible(NULL))
  repeats <- read_csv_files(repeat_paths)
  repeats <- repeats[order(repeats$repeat_id, repeats$mode), , drop = FALSE]
  utils::write.csv(repeats, file.path(output_dir, "all_repeat_results.csv"),
                   row.names = FALSE)
  measures <- c("sensitivity", "PPV", "specificity", "NPV", "accuracy", "Jaccard")
  summary_rows <- list()
  ix <- 0L
  for (mode in c("without_threshold", "with_threshold")) {
    sub <- repeats[repeats$mode == mode, , drop = FALSE]
    for (metric in measures) {
      v <- sub[[metric]]
      v <- v[is.finite(v)]
      ix <- ix + 1L
      summary_rows[[ix]] <- data.frame(
        mode = mode, metric = metric,
        n_complete_repeats = nrow(sub), n_defined = length(v),
        mean = if (length(v)) mean(v) else NA_real_,
        SD = if (length(v) > 1L) stats::sd(v) else NA_real_,
        q025 = if (length(v)) unname(stats::quantile(v, .025)) else NA_real_,
        q975 = if (length(v)) unname(stats::quantile(v, .975)) else NA_real_)
    }
  }
  summary <- do.call(rbind, summary_rows)
  utils::write.csv(summary, file.path(output_dir, "CV_summary.csv"),
                   row.names = FALSE)
  cat("\nCurrent summary (repeat-level metrics, NOT mean of fold ratios):\n")
  print(summary[summary$metric %in% c("sensitivity", "PPV"), ], row.names = FALSE)
  invisible(summary)
}

# ------------------ 7. 200 x 10 FOLDS ------------------
# Each repeat writes its own files. It is therefore safe to run repeats
# concurrently; ONLY the parent process updates the global summaries.
process_one_repeat <- function(repeat_id) {
  cat("\n================ REPEAT ", repeat_id, "/", n_repeat,
      " ================\n", sep = "")

  # Stratify by treatment/event/reference-rule indicator.
  # Reference rule is NOT used in forest/profile/leaf fitting.
  set.seed(20261105 + repeat_id)
  strata <- interaction(dat$arms, dat$cens, dat$reference_H, drop = TRUE)
  fold_id <- integer(nrow(dat))
  for (ids in split(seq_len(nrow(dat)), strata)) {
    labels <- rep(sample.int(n_fold), length.out = length(ids))
    fold_id[ids] <- labels[sample.int(length(labels))]
  }
  if (any(tabulate(fold_id, nbins = n_fold) == 0L)) {
    stop("At least one fold is empty in repeat ", repeat_id)
  }
  utils::write.csv(data.frame(repeat_id = repeat_id, id = dat$id,
                              source_row = dat$source_row, fold = fold_id),
                   file.path(output_dir,
                     sprintf("fold_assignment_%03d.csv", repeat_id)),
                   row.names = FALSE)

  for (fold in folds_to_run) {
    prefix <- sprintf("repeat_%03d_fold_%02d", repeat_id, fold)
    meta_path <- file.path(output_dir, "fold_results", paste0(prefix, ".csv"))
    pred_path <- file.path(output_dir, "fold_predictions", paste0(prefix, ".csv"))
    if (file.exists(meta_path)) {
      old <- tryCatch(read.csv(meta_path), error = function(e) NULL)
      if (!is.null(old) && nrow(old) == 1L &&
          old$status %in% c("ok", "no_valid_profile", "no_estimable_HR") &&
          file.exists(pred_path)) {
        cat(prefix, ": completed; skipping.\n")
        next
      }
    }
    train <- dat[fold_id != fold, , drop = FALSE]
    test <- dat[fold_id == fold, , drop = FALSE]
    cat(prefix, ": train=", nrow(train), ", test=", nrow(test), "\n", sep = "")
    flush.console()
    start <- proc.time()["elapsed"]
    out <- tryCatch(run_one_fold(train, test, repeat_id, fold),
                    error = function(e) e)
    if (inherits(out, "error")) {
      row <- make_fold_row(repeat_id, fold, nrow(train), nrow(test))
      row$status <- "failed"
      row$error <- conditionMessage(out)
      # Never generate FALSE predictions for a technical failure.
      if (file.exists(pred_path)) file.remove(pred_path)
      cat("  FAILED: ", row$error, "\n", sep = "")
    } else {
      row <- out$row
      utils::write.csv(out$predictions, pred_path, row.names = FALSE)
    }
    row$elapsed_seconds <- unname(proc.time()["elapsed"] - start)
    utils::write.csv(row, meta_path, row.names = FALSE)
    cat("  status=", row$status,
        "; p_leaf=", signif(row$min_interaction_p, 4),
        "; HR=", signif(row$candidate_HR_train, 4),
        "; no_threshold n=", row$n_pred_without_threshold,
        "; with_threshold n=", row$n_pred_with_threshold, "\n", sep = "")
    if (row$status == "failed" && stop_on_error) stop(prefix, ": ", row$error)
    rm(out)
    invisible(gc(verbose = FALSE))
  }

  # A complete 10-fold repetition: pool ALL out-of-fold predictions
  # before computing sensitivity and PPV.
  one_repeat <- aggregate_one_repeat(repeat_id, nrow(dat))
  if (!is.null(one_repeat)) {
    utils::write.csv(one_repeat,
      file.path(output_dir, "repeat_results",
                sprintf("repeat_%03d.csv", repeat_id)), row.names = FALSE)
    cat("Completed repeat ", repeat_id, "\n", sep = "")
  } else {
    cat("Repeat ", repeat_id,
        " incomplete (partial folds or technical failures); no CV point computed.\n",
        sep = "")
  }
  invisible(repeat_id)
}

# Allocate parallel workers according to LSF cores; no oversubscription.
# Set CV_WORKERS to 10, 15, 20, or 25 in your job script to tune memory.
workers_requested <- suppressWarnings(as.integer(Sys.getenv("CV_WORKERS", "25")))
lsf_slots <- suppressWarnings(as.integer(Sys.getenv("LSB_DJOB_NUMPROC", "1")))
if (!is.finite(workers_requested) || workers_requested < 1L)
  stop("CV_WORKERS must be a positive integer.")
if (!is.finite(lsf_slots) || lsf_slots < 1L) lsf_slots <- 1L
workers <- min(workers_requested, lsf_slots, n_repeat)
if (.Platform$OS.type == "windows" && workers > 1L)
  stop("Forked parallel CV requires Linux/macOS; set CV_WORKERS=1 on Windows.")
cat("CV settings: n_repeat=", n_repeat, ", n_fold=", n_fold,
    ", p_star=", p_star, ", workers=", workers,
    ", TEST=", cv_test, "\n", sep = "")
cat("Results: ", output_dir, "\n", sep = "")
flush.console()

# Work in batches of size workers. Rebuild summaries after EACH batch,
# so an LSF time limit still leaves fold/repeat CSVs and recent summaries.
for (batch_start in seq.int(1L, n_repeat, by = workers)) {
  batch_ids <- seq.int(batch_start, min(batch_start + workers - 1L, n_repeat))
  cat("\n===== Starting repeat batch ", min(batch_ids), "-", max(batch_ids),
      " / ", n_repeat, " =====\n", sep = "")
  run_safe <- function(rep_id) {
    tryCatch({
      process_one_repeat(rep_id)
      list(repeat_id = rep_id, ok = TRUE, message = "")
    }, error = function(e) {
      msg <- conditionMessage(e)
      cat("REPEAT ", rep_id, " UNEXPECTED ERROR: ", msg, "\n", sep = "")
      list(repeat_id = rep_id, ok = FALSE, message = msg)
    })
  }
  batch_status <- if (workers == 1L) {
    lapply(batch_ids, run_safe)
  } else {
    parallel::mclapply(batch_ids, run_safe,
                       mc.cores = min(workers, length(batch_ids)),
                       mc.preschedule = FALSE, mc.set.seed = FALSE)
  }
  failures <- vapply(batch_status, function(x) {
    !is.list(x) || !isTRUE(x$ok)
  }, logical(1))
  if (any(failures)) {
    cat("WARNING: some repeats failed unexpectedly in this batch: ",
        paste(batch_ids[failures], collapse = ","), "\n", sep = "")
  }
  write_current_summaries()
  gc(verbose = FALSE)
}

# ------------------ 8. FINAL OUTPUTS ------------------
write_current_summaries()
cat("\nFinished. Results directory: ", output_dir, "\n", sep = "")
cat("Main files: CV_summary.csv, all_repeat_results.csv, all_fold_results.csv\n")
cat("Each fold also has fold_results/*.csv and fold_predictions/*.csv\n")
cat("Any failed folds are retained as failed status, never as negative predictions.\n")
cat("Interpretation: reference_H is the full-data DISCOVERED subgroup, not truth.\n")
cat("PPV=NA when an algorithm predicts nobody. Do NOT recode it to 0.\n")

# Signal incomplete/error runs as nonzero LSF exit status while retaining CSVs.
if (cv_test) {
  test_meta_path <- file.path(output_dir, "fold_results",
                              "repeat_001_fold_01.csv")
  test_meta <- if (file.exists(test_meta_path)) utils::read.csv(test_meta_path) else NULL
  if (is.null(test_meta) || nrow(test_meta) != 1L ||
      !test_meta$status %in% c("ok", "no_valid_profile", "no_estimable_HR")) {
    stop("One-fold smoke test did not finish successfully. Check fold_results and LSF .err log.")
  }
} else {
  completed_repeat_paths <- list.files(file.path(output_dir, "repeat_results"),
                  pattern = "^repeat_[0-9]{3}\\.csv$", full.names = TRUE)
  if (length(completed_repeat_paths) != n_repeat) {
    stop("Only ", length(completed_repeat_paths), " of ", n_repeat,
         " repetitions completed. Completed fold files are saved; rerun the same job to resume.")
  }
}
