# Run 01_classification.R first. Use the full cohort and the first eligible episode per patient.
library(MatchIt)
library(sandwich)

stopifnot(!anyNA(d$surgery_datetime[duplicated(d$person_id_hosp) |
                                       duplicated(d$person_id_hosp, fromLast = TRUE)]))
first <- order(d$surgery_datetime, seq_len(nrow(d)))
analysis <- as.data.frame(d[sort(first[!duplicated(d$person_id_hosp[first])]), ])
analysis$Gender <- factor(analysis$Gender, levels = 1:2, labels = c("Male", "Female"))
analysis$Hours_ER_Surgery[analysis$Hours_ER_Surgery < 0] <- NA_real_
analysis$wait_group <- cut(analysis$Hours_ER_Surgery, c(0, 24, 48, Inf),
                           labels = c("<=24 h", ">24 to 48 h", ">48 h"))
analysis$Delay_over_24 <- as.integer(analysis$Hours_ER_Surgery > 24)
analysis$Hemoglobin_low <- as.integer(analysis$Hemoglobin_First < 10)
analysis$RDW_high <- as.integer(analysis$RDW_First > 17)
analysis$Creatinine_high <- as.integer(analysis$Creatinine_First > 1.4)

odds_ratios <- function(fit, clusters, name) {
  if (!fit$converged) stop("Logistic regression did not converge for ", name)
  b <- coef(fit)
  se <- sqrt(diag(vcovCL(fit, cluster = clusters, fix = TRUE)))[names(b)]
  se[!is.finite(se) | se <= 0] <- NA_real_
  data.frame(Analysis = name, Term = names(b), Patients = nobs(fit), OR = exp(b),
             CI_lower_95 = exp(b - qnorm(.975) * se), CI_upper_95 = exp(b + qnorm(.975) * se),
             P_value = 2 * pnorm(-abs(b / se)), row.names = NULL)
}

# Match >96 h to <48 h with up to two controls, exact sex matching and no replacement.
psm_data <- subset(analysis, Hours_ER_Surgery < 48 | Hours_ER_Surgery > 96)
psm_data$delay_group <- as.integer(psm_data$Hours_ER_Surgery > 96)
covariates <- c("Age", "Gender", "Creatinine_First", "Hemoglobin_First", "RDW_First")
psm_data <- psm_data[complete.cases(psm_data[covariates]), , drop = FALSE]
psm_model <- matchit(
  delay_group ~ Age + Creatinine_First + Hemoglobin_First + RDW_First,
  data = psm_data, method = "nearest", distance = "glm", link = "logit",
  exact = ~ Gender, estimand = "ATT", replace = FALSE, caliper = .05,
  std.caliper = TRUE, ratio = 2
)
balance <- summary(psm_model, addlvariables = ~ Gender, data = psm_data)
matched <- match.data(psm_model, data = psm_data)
matched_rates <- matched |>
  group_by(delay_group) |>
  summarize(Patients = n(), Deaths = sum(class),
            Observed_mortality_pct = 100 * mean(class),
            Weighted_mortality_pct = 100 * weighted.mean(class, weights), .groups = "drop")
matched_fit <- glm(class ~ delay_group, data = matched, weights = weights, family = quasibinomial())
matched_or <- odds_ratios(matched_fit, matched$subclass, "Matched delay >96 h vs <48 h")

# Main categorical-delay regression and the four reported interaction analyses.
formulas <- list(
  Categorical_delay = class ~ wait_group + Age + Gender + Creatinine_First + Hemoglobin_First + RDW_First,
  Hemoglobin_delay = class ~ Age + Gender + Creatinine_First + RDW_First + Hemoglobin_low * Delay_over_24,
  Sex_delay = class ~ Age + Creatinine_First + RDW_First + Gender * Delay_over_24,
  RDW_delay = class ~ Age + Gender + Creatinine_First + Hemoglobin_First + RDW_high * Delay_over_24,
  Creatinine_delay = class ~ Age + Gender + RDW_First + Hemoglobin_First + Creatinine_high * Delay_over_24
)
cohort_or <- bind_rows(lapply(names(formulas), function(name) {
  f <- formulas[[name]]
  complete <- analysis[complete.cases(analysis[all.vars(f)]), , drop = FALSE]
  odds_ratios(glm(f, data = complete, family = binomial(), na.action = na.fail),
              complete$person_id_hosp, name)
}))
wait_counts <- table(Wait_group = analysis$wait_group, Death = factor(analysis$class, levels = 0:1))
write_csv(as.data.frame(wait_counts), "outputs/mortality_by_wait.csv")
write_csv(matched_rates, "outputs/matched_mortality.csv")
write_csv(data.frame(Covariate = rownames(balance$sum.all),
                     SMD_before = balance$sum.all[, "Std. Mean Diff."],
                     SMD_after = balance$sum.matched[rownames(balance$sum.all), "Std. Mean Diff."]),
          "outputs/matching_balance.csv")
write_csv(filter(bind_rows(matched_or, cohort_or), Term != "(Intercept)"),
          "outputs/mortality_regressions.csv")
