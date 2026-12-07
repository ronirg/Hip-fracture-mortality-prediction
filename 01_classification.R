# Run first in a fresh R session, from paper_reproduction/. Scripts 02–05 reuse these objects.
library(readr)
library(dplyr)
library(caret)
library(pROC)
library(xgboost)
library(ggplot2)

if (!exists("data_file")) data_file <- "synthetic_data_for_model.csv"
d <- read_csv(data_file, show_col_types = FALSE, name_repair = "minimal",
              col_types = cols(person_id_hosp = col_character(),
                               visit_occurrence_id_hosp = col_character(),
                               surgery_datetime = col_datetime()))
d$Procedure_Source <- factor(d$Procedure_Source)
id_columns <- c("person_id_hosp", "visit_occurrence_id_hosp", "surgery_datetime")
stopifnot(all(c(id_columns, "class", "Time_Window") %in% names(d)),
          !anyNA(d$person_id_hosp), all(nzchar(d$person_id_hosp)),
          !anyNA(d$visit_occurrence_id_hosp), !anyDuplicated(d$visit_occurrence_id_hosp),
          all(d$class %in% 0:1))

# Stratify by whether a patient had any mortality outcome. All visits stay together.
patients <- d |>
  group_by(person_id_hosp) |>
  summarize(any_death = any(class == 1L), .groups = "drop")
sample_ids <- function(patient_table, fraction) {
  index <- createDataPartition(factor(patient_table$any_death), p = fraction, list = FALSE)
  patient_table$person_id_hosp[as.integer(index)]
}
set.seed(42)
train_ids <- sample_ids(patients, .70)
remaining <- patients[!patients$person_id_hosp %in% train_ids, ]
validation_ids <- sample_ids(remaining, .50)
test_ids <- setdiff(remaining$person_id_hosp, validation_ids)
split_rows <- lapply(list(train = train_ids, validation = validation_ids, test = test_ids),
                     function(ids) which(d$person_id_hosp %in% ids))
predictors <- setdiff(names(d), c(id_columns, "class", "Time_Window"))
encoder <- dummyVars(~ ., data = as.data.frame(d[split_rows$train, predictors]))
sets <- lapply(split_rows, function(rows) {
  data <- d[rows, ]
  encoded <- predict(encoder, newdata = as.data.frame(data[predictors]))
  stopifnot(nrow(encoded) == nrow(data), length(unique(data$class)) == 2L)
  list(data = data, encoded = encoded,
       matrix = xgb.DMatrix(encoded, label = data$class))
})

# Tune on validation AUC, then refit on train at the winning number of rounds.
params <- list(objective = "binary:logistic", eval_metric = "auc",
               scale_pos_weight = 1, min_child_weight = 1, nthread = 1)
grid <- expand.grid(max_depth = c(2, 3), eta = c(.05, .03, .1),
                    subsample = c(.6, .8, 1), colsample_bytree = c(.8, 1))
tuned <- names(grid)
grid$validation_auc <- NA_real_
grid$best_rounds <- NA_integer_
eval_arg <- if ("evals" %in% names(formals(xgb.train))) "evals" else "watchlist"
evaluation <- setNames(list(list(train = sets$train$matrix,
                                 valid = sets$validation$matrix)), eval_arg)
for (i in seq_len(nrow(grid))) {
  set.seed(42)
  fit <- do.call(xgb.train, c(list(
    params = modifyList(params, as.list(grid[i, tuned])),
    data = sets$train$matrix, nrounds = 1000L, verbose = 0,
    early_stopping_rounds = 10L, maximize = TRUE
  ), evaluation))
  grid$validation_auc[i] <- as.numeric(xgb.attr(fit, "best_score"))
  grid$best_rounds[i] <- as.integer(xgb.attr(fit, "best_iteration")) + 1L
}
winner <- grid[which.max(grid$validation_auc), ]
set.seed(42)
xgb_model <- xgb.train(modifyList(params, as.list(winner[tuned])), sets$train$matrix,
                       nrounds = winner$best_rounds, verbose = 0)
evaluation_sets <- c("validation", "test")
for (split in evaluation_sets) {
  sets[[split]]$probability <- predict(xgb_model, sets[[split]]$matrix)
}

# Maximize validation sensitivity subject to at least 80% specificity.
validation_roc <- roc(sets$validation$data$class, sets$validation$probability,
                      levels = 0:1, direction = "<", quiet = TRUE)
eligible <- which(validation_roc$specificities >= .80)
cutoff <- eligible[order(-validation_roc$sensitivities[eligible],
                         -validation_roc$specificities[eligible])[1L]]
classification_threshold <- validation_roc$thresholds[cutoff]
dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
write_csv(grid, "outputs/hyperparameter_grid.csv")
write_csv(winner, "outputs/selected_model_settings.csv")

calibration_metrics <- function(predicted, observed) {
  brier_score <- mean((predicted - observed)^2)
  if (length(unique(observed)) < 2L) {
    return(c(brier_score = brier_score, calibration_intercept = NA_real_,
             calibration_slope = NA_real_))
  }

  epsilon <- 1e-6
  logit_predicted <- qlogis(pmin(pmax(predicted, epsilon), 1 - epsilon))
  intercept_fit <- glm(observed ~ 1 + offset(logit_predicted), family = binomial())
  slope_fit <- glm(observed ~ logit_predicted, family = binomial())

  c(
    brier_score = brier_score,
    calibration_intercept = if (intercept_fit$converged) coef(intercept_fit)[["(Intercept)"]] else NA_real_,
    calibration_slope = if (slope_fit$converged) coef(slope_fit)[["logit_predicted"]] else NA_real_
  )
}

# Resample patients with replacement and retain every episode of each sampled patient.
bootstrap_performance <- function(predicted, observed, patient_id, split_name,
                                  threshold, n_boot = 1000L) {
  stopifnot(length(predicted) == length(observed), length(observed) == length(patient_id))
  episode_indices <- split(seq_along(patient_id), patient_id)
  n_patients <- length(episode_indices)

  measure <- function(index) {
    probability <- predicted[index]
    outcome <- observed[index]
    positive <- probability >= threshold
    tp <- sum(positive & outcome == 1L)
    fp <- sum(positive & outcome == 0L)
    tn <- sum(!positive & outcome == 0L)
    fn <- sum(!positive & outcome == 1L)
    auc <- if ((tp + fn) > 0L && (tn + fp) > 0L) {
      as.numeric(pROC::auc(outcome, probability, levels = c(0, 1),
                           direction = "<", quiet = TRUE))
    } else {
      NA_real_
    }

    c(
      auc = auc,
      accuracy = (tp + tn) / length(index),
      sensitivity = tp / (tp + fn),
      specificity = tn / (tn + fp),
      ppv = tp / (tp + fp),
      f1 = (2 * tp) / (2 * tp + fp + fn),
      calibration_metrics(probability, outcome)
    )
  }

  estimate <- measure(seq_along(observed))
  replicates <- replicate(n_boot, {
    sampled_patients <- sample.int(n_patients, n_patients, replace = TRUE)
    index <- unlist(episode_indices[sampled_patients], use.names = FALSE)
    suppressWarnings(measure(index))
  })
  intervals <- apply(replicates, 1, function(values) {
    values <- values[is.finite(values)]
    if (length(values) < 2L) return(c(NA_real_, NA_real_))
    quantile(values, probs = c(0.025, 0.975), names = FALSE)
  })

  data.frame(
    split = split_name,
    metric = names(estimate),
    estimate = ifelse(is.finite(estimate), estimate, NA_real_),
    ci_lower_95 = intervals[1L, ],
    ci_upper_95 = intervals[2L, ],
    classification_threshold = threshold,
    patients = n_patients,
    episodes = length(observed),
    deaths = sum(observed == 1L),
    bootstrap_replicates = n_boot,
    valid_bootstrap_replicates = rowSums(is.finite(replicates)),
    row.names = NULL
  )
}

assess_calibration <- function(predicted, observed, set_name) {
  calibration <- data.frame(predicted, observed)
  decile_points <- calibration %>%
    mutate(decile = ntile(predicted, 10)) %>%
    group_by(decile) %>%
    summarize(
      predicted = mean(predicted),
      observed = mean(observed),
      count = n(),
      .groups = "drop"
    )

  smooth_fit <- glm(
    observed ~ splines::ns(predicted, df = 3),
    family = binomial(),
    data = calibration
  )
  curve_data <- data.frame(
    predicted = seq(min(predicted), max(predicted), length.out = 200)
  )
  curve_data$observed <- predict(smooth_fit, newdata = curve_data, type = "response")

  metrics <- calibration_metrics(predicted, observed)

  plot <- ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50") +
    geom_line(data = curve_data, aes(predicted, observed), color = "blue") +
    geom_point(data = decile_points, aes(predicted, observed), color = "red", size = 2) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title = paste(set_name, "calibration"),
      subtitle = sprintf(
        "Brier score = %.4f | Calibration intercept = %.3f | Calibration slope = %.3f",
        metrics[["brier_score"]], metrics[["calibration_intercept"]],
        metrics[["calibration_slope"]]
      ),
      x = "Predicted probability of 1-year mortality",
      y = "Observed proportion of 1-year mortality"
    ) +
    theme_minimal()

  list(
    metrics = metrics,
    deciles = decile_points,
    plot = plot
  )
}

# Bootstrap the fixed fitted model and threshold, resampling whole patients.
set.seed(42)
performance <- bind_rows(lapply(evaluation_sets, function(split) {
  s <- sets[[split]]
  calibration <- assess_calibration(s$probability, s$data$class, tools::toTitleCase(split))
  ggsave(file.path("figures", paste0("calibration_", split, ".png")), calibration$plot,
         width = 8, height = 6, dpi = 300)
  bootstrap_performance(s$probability, s$data$class, s$data$person_id_hosp,
                        split, classification_threshold)
}))
write_csv(performance, "outputs/model_performance.csv")
