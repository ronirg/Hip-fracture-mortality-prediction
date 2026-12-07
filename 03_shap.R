# Run 01_classification.R first in the same session. Explains held-out test predictions.
library(shapviz)
shap_matrix <- sets$test$matrix
shap_encoded <- sets$test$encoded
shap_probability <- sets$test$probability
shap_label <- sets$test$data$class
shap_split_label <- "held-out test set"

# Use the measurement units reported in Table 1. Platelet counts follow the
# conventional concentration scale consistent with the values in that table.
feature_units <- c(
  Age = "years",
  Hours_ER_Surgery = "h",
  Creatinine_First = "mg/dL",
  Glucose_First = "mg/dL",
  Potassium_First = "mmol/L",
  Sodium_First = "mmol/L",
  Leukocytes_First = "\u00d710\u00b3/\u00b5L",
  Hematocrit_First = "%",
  MCV_First = "fL",
  MCH_First = "pg",
  MCHC_First = "g/dL",
  RDW_First = "%",
  Platelet_Mean_Volume_First = "fL",
  `Neutrophils/100_Leukocytes_First` = "%",
  `Lymphocytes/100_Leukocytes_First` = "%",
  `Monocytes/100_Leukocytes_First` = "%",
  `Basophils/100_Leukocytes_First` = "%",
  Neutrophils_First = "\u00d710\u00b3/\u00b5L",
  Lymphocytes_First = "\u00d710\u00b3/\u00b5L",
  Monocytes_First = "\u00d710\u00b3/\u00b5L",
  Eosinophils_First = "\u00d710\u00b3/\u00b5L",
  Basophils_First = "\u00d710\u00b3/\u00b5L",
  Hemoglobin_First = "g/dL",
  Erythrocytes_First = "\u00d710\u2076/\u00b5L",
  Platelets_First = "\u00d710\u00b3/\u00b5L"
)

shap_feature_names <- function(feature) {
  feature <- gsub("`", "", feature, fixed = TRUE)
  name <- sub("_First$", "", feature)
  name <- sub("/100_Leukocytes$", " among leukocytes", name)
  name <- gsub("_", " ", name, fixed = TRUE)
  name[feature == "Hours_ER_Surgery"] <- "ER-to-surgery time"
  name
}

shap_feature_labels <- function(feature) {
  name <- shap_feature_names(feature)
  unit <- unname(feature_units[gsub("`", "", feature, fixed = TRUE)])
  ifelse(is.na(unit), name, paste0(name, " (", unit, ")"))
}

shap_contributions <- predict(xgb_model, newdata = shap_matrix, predcontrib = TRUE)
feature_columns <- seq_len(ncol(shap_encoded))
bias_column <- ncol(shap_encoded) + 1L
stopifnot(
  is.matrix(shap_contributions),
  nrow(shap_contributions) == nrow(shap_encoded),
  length(shap_label) == nrow(shap_encoded),
  ncol(shap_contributions) == bias_column,
  isTRUE(all.equal(unname(plogis(rowSums(shap_contributions))),
                   as.numeric(shap_probability), tolerance = 1e-5))
)

# Each contribution is on the log-odds scale. The final column is the baseline.
shap_values <- shap_contributions[, feature_columns, drop = FALSE]
colnames(shap_values) <- colnames(shap_encoded)
shap_explanation <- shapviz::shapviz(
  shap_values,
  X = as.data.frame(shap_encoded, optional = TRUE),
  baseline = shap_contributions[1L, bias_column]
)

mean_abs_shap <- sort(colMeans(abs(shap_values)), decreasing = TRUE)
shap_importance <- data.frame(
  rank = seq_along(mean_abs_shap),
  feature = names(mean_abs_shap),
  mean_absolute_shap = unname(mean_abs_shap)
)

# Cap ER-to-surgery time at its 99th percentile for beeswarm colors.
delay <- shap_explanation$X[["Hours_ER_Surgery"]]
delay_p99 <- quantile(delay, probs = 0.99, na.rm = TRUE, names = FALSE)
shap_for_beeswarm <- shap_explanation
shap_for_beeswarm$X[["Hours_ER_Surgery"]] <- pmin(delay, delay_p99)

set.seed(42)
shap_summary_plot <- sv_importance(shap_for_beeswarm, kind = "beeswarm", max_display = 20L) +
  scale_y_discrete(labels = shap_feature_labels) +
  labs(
    x = "SHAP value (log odds of 1-year mortality)",
    caption = sprintf(
      "ER-to-surgery time color capped at the 99th percentile (%.1f h).",
      delay_p99
    )
  )

top_features <- head(shap_importance$feature, 6L)
zoom_limits <- list(Hours_ER_Surgery = c(0, 120), Creatinine_First = c(0, 3))

dependence_panel <- function(feature, limits = NULL) {
  panel <- sv_dependence(shap_explanation, v = feature, color_var = NULL, na.rm = TRUE) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    coord_cartesian(xlim = limits) +
    labs(x = shap_feature_labels(feature), y = "SHAP value (log odds)")

  if (feature == "Gender") {
    panel <- panel + scale_x_continuous(breaks = c(1, 2), labels = c("Male", "Female"))
  }
  panel
}

shap_dependence_zoom_plot <- patchwork::wrap_plots(
  lapply(top_features, function(feature) dependence_panel(feature, zoom_limits[[feature]])),
  ncol = 3L
) +
  patchwork::plot_annotation(
    caption = "Selected x-axis ranges are zoomed."
  )

shap_subgroup_definitions <- data.frame(
  feature = c(
    "Creatinine_First", "Erythrocytes_First", "Glucose_First", "Hematocrit_First",
    "Hemoglobin_First", "Hours_ER_Surgery", "INR_First", "Potassium_First"
  ),
  comparison = c(">", "<", ">", "<", "<", ">", ">", ">"),
  cutoff = c(1.4, 3.5, 250, 30, 10, 96, 1.2, 5)
)
subgroup_units <- unname(feature_units[shap_subgroup_definitions$feature])
shap_subgroup_definitions$segment <- with(shap_subgroup_definitions, paste0(
  shap_feature_names(feature), " ", comparison, " ", cutoff,
  ifelse(is.na(subgroup_units), "", paste0(" ", subgroup_units))
))
stopifnot(all(shap_subgroup_definitions$feature %in% colnames(shap_encoded)))

subgroup_shap_values <- shap_values[
  , !grepl("_(Last|SD|Std)$", colnames(shap_values), ignore.case = TRUE), drop = FALSE
]

shap_subgroup_rows <- lapply(seq_len(nrow(shap_subgroup_definitions)), function(i) {
  definition <- shap_subgroup_definitions[i, ]
  values <- shap_encoded[, definition$feature]
  which(if (definition$comparison == ">") {
    values > definition$cutoff
  } else {
    values < definition$cutoff
  })
})

summarize_subgroups <- function(segment_rows) {
  do.call(rbind, lapply(seq_along(segment_rows), function(i) {
    rows <- segment_rows[[i]]
    counts <- data.frame(
      segment = shap_subgroup_definitions$segment[i], eligible_episodes = length(rows),
      observed_mortality_pct = if (length(rows)) 100 * mean(shap_label[rows] == 1L) else NA_real_
    )
    if (length(rows) == 0L) {
      return(cbind(
        counts, rank = NA_integer_, feature = NA_character_, mean_shap = NA_real_,
        mean_absolute_shap = NA_real_, positive_percent = NA_real_,
        negative_percent = NA_real_, zero_percent = NA_real_
      ))
    }

    values <- subgroup_shap_values[rows, , drop = FALSE]
    ranked_mean_shap <- sort(colMeans(values), decreasing = TRUE)
    values <- values[, names(ranked_mean_shap), drop = FALSE]
    cbind(counts, data.frame(
      rank = seq_along(ranked_mean_shap),
      feature = names(ranked_mean_shap),
      mean_shap = unname(ranked_mean_shap),
      mean_absolute_shap = unname(colMeans(abs(values))),
      positive_percent = unname(100 * colMeans(values > 0)),
      negative_percent = unname(100 * colMeans(values < 0)),
      zero_percent = unname(100 * colMeans(values == 0))
    ))
  }))
}

# Rank by signed means. Use the existing validation-selected threshold for TP + FP.
shap_subgroups_all <- summarize_subgroups(shap_subgroup_rows)
shap_high_risk <- shap_probability >= classification_threshold
shap_high_risk_rows <- lapply(shap_subgroup_rows, function(rows) rows[shap_high_risk[rows]])
shap_subgroups_high_risk <- summarize_subgroups(shap_high_risk_rows)

plot_shap_subgroup_means <- function(summary, n_features, title, subtitle) {
  counts <- summary[!duplicated(summary$segment), ]
  mortality <- ifelse(is.na(counts$observed_mortality_pct), "n/a",
                      sprintf("%.1f%%", counts$observed_mortality_pct))
  segment_labels <- setNames(
    sprintf("%s (n = %d, OM = %s)", counts$segment, counts$eligible_episodes, mortality),
    counts$segment
  )
  plot_data <- subset(summary, !is.na(rank) & rank <= n_features)
  plot_data$mean_direction <- with(
    plot_data,
    factor(ifelse(mean_shap > 0, "Positive", ifelse(mean_shap < 0, "Negative", "Zero")),
           levels = c("Positive", "Negative", "Zero"))
  )
  ggplot(plot_data, aes(x = feature, y = segment)) +
  geom_point(
    aes(size = abs(mean_shap), fill = mean_direction),
    shape = 21, colour = "#364152", stroke = 0.25
  ) +
  geom_text(aes(label = sprintf("%.0f%%", positive_percent)),
            nudge_x = 0.18, hjust = 0, size = 2.8, show.legend = FALSE) +
  scale_size_continuous(name = "Magnitude of mean\nSHAP (log odds)", range = c(2.2, 6)) +
  scale_fill_manual(
    name = "Sign of mean SHAP",
    values = c(Positive = "#24639A", Negative = "#B74B12", Zero = "#686F76")
  ) +
  scale_x_discrete(labels = shap_feature_labels, expand = expansion(add = c(0.6, 0.95))) +
  scale_y_discrete(limits = shap_subgroup_definitions$segment, labels = segment_labels) +
  guides(
    size = guide_legend(override.aes = list(shape = 21, fill = "#24639A")),
    fill = guide_legend(override.aes = list(shape = 21, size = 3))
  ) +
  labs(
    title = title,
    subtitle = subtitle,
    x = "Feature",
    y = "Patient subgroup"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

shap_subgroups_all_plot <- plot_shap_subgroup_means(
  shap_subgroups_all, 4L, "Top SHAP contributors by patient subgroup",
  paste("All eligible episodes in the", shap_split_label)
)
shap_high_risk_signed_plot <- plot_shap_subgroup_means(
  shap_subgroups_high_risk, 6L, "Top contributors by signed mean SHAP",
  paste("Predicted-high-risk episodes in the", shap_split_label)
)


write_csv(shap_importance, "outputs/shap_importance_test.csv")
# Include a UTF-8 marker so spreadsheet apps recognize symbols in the units.
write_excel_csv(shap_subgroups_all, "outputs/shap_subgroups_test.csv")
ggsave("figures/shap_global_test.png", shap_summary_plot, width = 8, height = 8, dpi = 300)
ggsave("figures/shap_dependence_test.png", shap_dependence_zoom_plot, width = 11, height = 8, dpi = 300)
ggsave("figures/shap_subgroups_test.png", shap_subgroups_all_plot,
       width = 12, height = 7, dpi = 600, bg = "white")
ggsave("figures/shap_subgroups_high_risk_test.png", shap_high_risk_signed_plot,
       width = 14, height = 7, dpi = 600, bg = "white")
