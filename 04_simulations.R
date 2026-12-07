# Run 01_classification.R first. Edit model inputs for all eligible validation and test episodes.
# Each estimate is a signed change in predicted mortality with a patient-cluster bootstrap CI.
bootstrap_change_pp <- function(change_pp, patient_id, n_boot = 1000L) {
  patient_index <- match(patient_id, unique(patient_id))
  n_patients <- length(unique(patient_index))
  if (n_patients < 2L) return(c(NA_real_, NA_real_))
  totals <- rowsum(cbind(change = change_pp, episodes = 1), patient_index, reorder = FALSE)
  means <- replicate(n_boot, {
    selected <- sample.int(n_patients, n_patients, replace = TRUE)
    sum(totals[selected, "change"]) / sum(totals[selected, "episodes"])
  })
  quantile(means, c(.025, .975), names = FALSE)
}

simulate_edit <- function(s, rows, replacements, scenario, panel) {
  before <- s$probability[rows]
  after <- numeric()
  if (length(rows)) {
    edited <- s$encoded[rows, , drop = FALSE]
    for (feature in names(replacements)) edited[, feature] <- replacements[[feature]]
    after <- predict(xgb_model, xgb.DMatrix(edited))
  }
  ids <- s$data$person_id_hosp[rows]
  change <- 100 * (after - before)
  ci <- bootstrap_change_pp(change, ids)
  data.frame(panel, scenario, patients = length(unique(ids)), episodes = length(rows),
             observed_mortality_pct = 100 * mean(s$data$class[rows]),
             before_pct = 100 * mean(before), after_pct = 100 * mean(after),
             change_pp = mean(change), lower_95 = ci[1], upper_95 = ci[2],
             replacements = paste(names(replacements), signif(replacements, 5), collapse = ", "))
}

labs <- data.frame(
  feature = c("Creatinine_First", "Glucose_First", "INR_First", "Erythrocytes_First",
              "Hematocrit_First", "Hemoglobin_First", "Potassium_First"),
  label = c("Creatinine", "Glucose", "INR", "RBC", "Hematocrit", "Hemoglobin", "Potassium"),
  unit = c(" mg/dL", " mg/dL", "", " (10^6/uL)", "%", " g/dL", " mmol/L"),
  comparison = c(">", ">", ">", "<", "<", "<", ">"),
  cutoff = c(1.4, 250, 1.2, 3.5, 30, 10, 5),
  target = c(.92, 150, 1, 4.8, 42, 12, 4)
)
delay_labels <- c(">96 h to 24 h", ">96 h to 48 h", ">48 h to 24 h", ">48 h to 48 h",
                  ">24 h to 20 h", ">24 h to 24 h", "24 to 48 h to 6 h", "10 to <24 h to 6 h")
delay_targets <- c(24, 48, 24, 48, 20, 24, 6, 6)

# Use an observed complete CBC profile closest to the three reference medians.
anemia_cutoffs <- c(Hemoglobin_First = 10, Hematocrit_First = 30, Erythrocytes_First = 3.5)
anemia_features <- names(anemia_cutoffs)
cbc_features <- c(anemia_features, "MCV_First", "MCH_First", "MCHC_First", "RDW_First")
training <- sets$train$encoded
reference <- training[which(complete.cases(training[, cbc_features, drop = FALSE]) &
  rowSums(sweep(training[, anemia_features, drop = FALSE], 2L, anemia_cutoffs, ">=")) == 3L),
  anemia_features, drop = FALSE]
if (!nrow(reference)) stop("No complete training CBC meets the anemia reference criteria.")
center <- apply(reference, 2L, median)
scale <- apply(reference, 2L, IQR)
scale[scale == 0] <- 1
distance <- rowSums(sweep(sweep(reference, 2L, center), 2L, scale, "/")^2)
observed_profile <- reference[which.min(distance), ]

# Sensitivity targets are marginal training medians outside each scenario's eligibility rule.
training_targets <- setNames(vapply(seq_len(nrow(labs)), function(i) {
  x <- training[, labs$feature[i]]
  outside <- if (labs$comparison[i] == "<") x >= labs$cutoff[i] else x <= labs$cutoff[i]
  median(x[which(is.finite(x) & outside)])
}, numeric(1)), labs$feature)
stopifnot(all(is.finite(training_targets)))

run_labs <- function(s, targets, anemia_profile) {
  single <- lapply(seq_len(nrow(labs)), function(i) {
    feature <- labs$feature[i]
    x <- s$encoded[, feature]
    rows <- which(if (labs$comparison[i] == ">") x > labs$cutoff[i] else x < labs$cutoff[i])
    label <- paste0(labs$label[i], " ", labs$comparison[i], labs$cutoff[i],
                    if (feature == "Hematocrit_First") "%" else "",
                    " to ", signif(targets[[feature]], 4), labs$unit[i])
    simulate_edit(s, rows, targets[feature], label, "Single laboratory inputs")
  })
  # Apply both anemia edits to exactly the same episodes.
  cbc <- s$encoded[, cbc_features, drop = FALSE]
  rows <- which(complete.cases(cbc) & cbc[, "Hemoglobin_First"] < 10)
  bind_rows(single,
            simulate_edit(s, rows, anemia_profile["Hemoglobin_First"],
                          "Hemoglobin only", "Anemia profile comparison"),
            simulate_edit(s, rows, anemia_profile, "Hemoglobin, hematocrit, and RBC",
                          "Anemia profile comparison"))
}

set.seed(42)
simulations <- bind_rows(lapply(evaluation_sets, function(split) {
  s <- sets[[split]]
  wait <- s$encoded[, "Hours_ER_Surgery"]
  delay_rows <- list(wait > 96, wait > 96, wait > 48, wait > 48, wait > 24, wait > 24,
                     wait >= 24 & wait <= 48, wait >= 10 & wait < 24)
  delays <- bind_rows(lapply(seq_along(delay_targets), function(i) {
    simulate_edit(s, which(delay_rows[[i]]), c(Hours_ER_Surgery = delay_targets[i]),
                  delay_labels[i], "Surgical delay")
  }))
  bind_rows(
    mutate(bind_rows(run_labs(s, setNames(labs$target, labs$feature), observed_profile), delays),
           analysis = "Primary"),
    mutate(run_labs(s, training_targets, training_targets[anemia_features]),
           analysis = "Training medians")
  ) |> mutate(split = split)
}))
write_csv(simulations, "outputs/simulations.csv", na = "")

# Use the manuscript layout with an aligned scenario, count, and estimate column.
simulation_ticks <- function(rows) {
  values <- c(rows$change_pp, rows$lower_95, rows$upper_95)
  limits <- range(0, values[is.finite(values)])
  pretty(if (diff(limits) == 0) c(-1, 1) else limits, n = 4)
}
save_simulation_plot <- function(rows, file, ticks = simulation_ticks(rows)) {
  png(file, width = 2400, height = 1550, res = 300)
  on.exit(dev.off())
  par(mar = c(3.5, .7, .6, .7), xaxs = "i", yaxs = "i", family = "sans")
  sections <- unique(rows$panel)
  y <- rev(seq_len(nrow(rows))) + .95 * (length(sections) - match(rows$panel, sections))
  headings <- y[match(sections, rows$panel)] + .66
  header <- max(headings) + .85
  x <- function(value) .40 + .36 * (value - min(ticks)) / diff(range(ticks))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(.25, header + .38))
  segments(x(ticks), .44, x(ticks), max(headings) + .22, col = "#E0E7EC")
  segments(x(0), .44, x(0), max(headings) + .22, col = "#7890A1", lty = 2)
  rect(.01, headings - .25, .99, headings + .25, col = "#EDF3F6", border = NA)
  text(.02, headings, sections, adj = 0, font = 2, cex = .80, col = "#29465A")
  text(.02, header, "Scenario", adj = 0, font = 2, cex = .78)
  text(.37, header, "Episodes", adj = 1, font = 2, cex = .78)
  text(.98, header, "Change [95% CI], pp", adj = 1, font = 2, cex = .78)
  text(.02, y, rows$scenario, adj = 0, cex = .79, col = "#172B3C")
  text(.37, y, format(rows$episodes, trim = TRUE, big.mark = ","), adj = 1, cex = .79)

  blue <- "#24638E"
  segments(x(rows$lower_95), y, x(rows$upper_95), y, lwd = 1.4, col = blue)
  for (end in list(rows$lower_95, rows$upper_95)) {
    segments(x(end), y - .12, x(end), y + .12, col = blue)
  }
  points(x(rows$change_pp), y, pch = 19, cex = .87, col = blue)
  estimates <- ifelse(
    is.finite(rows$lower_95) & is.finite(rows$upper_95),
    sprintf("%.1f [%.1f, %.1f]", rows$change_pp, rows$lower_95, rows$upper_95),
    ifelse(is.finite(rows$change_pp), sprintf("%.1f [n/a]", rows$change_pp), "n/a")
  )
  text(.98, y, estimates, adj = 1, cex = .79)
  axis(1, at = x(ticks), labels = ticks, cex.axis = .79, tck = -.015,
       col = "#A2B2BE", col.axis = "#314D60")
  mtext("Mean change in predicted one-year mortality (percentage points)",
        side = 1, line = 2.05, cex = .83, col = "#172B3C")
}

test_simulations <- filter(simulations, split == "test")
primary <- filter(test_simulations, analysis == "Primary")
ticks <- simulation_ticks(primary)
save_simulation_plot(filter(primary, panel != "Surgical delay"),
                     "figures/simulation_laboratory.png", ticks)
delay_plot <- filter(primary, panel == "Surgical delay")
delay_plot$panel <- rep(c("Longer-wait scenarios", "Six-hour scenarios"), c(6L, 2L))
save_simulation_plot(delay_plot, "figures/simulation_delay.png", ticks)
save_simulation_plot(filter(test_simulations, analysis == "Training medians"),
                     "figures/simulation_laboratory_training_medians.png")
