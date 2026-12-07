# Run from paper_reproduction/ in a fresh R session. Writes synthetic_data_for_model.csv.
# All rows are generated from distributions below. No source patient data are read.
set.seed(4201)
n <- 1000L
patient <- c(seq_len(960), sample.int(960, 40))
repeat_visit <- duplicated(patient)
sex <- sample(c(1L, 2L), 960, replace = TRUE, prob = c(.31, .69))[patient]
age <- round(pmin(102, pmax(60, rnorm(960, 82, 8)[patient] + repeat_visit * 2)))
severity <- rnorm(n)
wait <- pmax(2, round(rlnorm(n, log(27) + .18 * severity, .82)))
creatinine <- round(exp(log(.92) + .19 * severity + rnorm(n, 0, .34)), 2)
hemoglobin <- round(12.2 - .55 * severity + rnorm(n, 0, 1.25), 2)
hematocrit <- round(3 * hemoglobin + rnorm(n, 0, 1.1), 2)
mcv <- round(rnorm(n, 88, 6), 2)
rbc <- round(10 * hematocrit / mcv + rnorm(n, 0, .12), 2)
rdw <- round(pmax(11, 14.3 + .55 * severity + rnorm(n, 0, 1.45)), 2)
leukocytes <- round(rlnorm(n, log(11), .34), 2)
neutrophil_pct <- pmin(94, pmax(40, 80 + 4 * severity + rnorm(n, 0, 8)))
lymphocyte_pct <- pmax(2, 94 - neutrophil_pct + rnorm(n, 0, 2))
monocyte_pct <- pmin(12, pmax(2, rnorm(n, 5.6, 1.7)))
basophil_pct <- runif(n, .05, .6)
risk_score <- .063 * (age - 82) + .46 * (sex == 1L) + .55 * log(creatinine / .92) +
  .27 * (rdw - 14.3) - .14 * (hemoglobin - 12.2) + .45 * log(wait / 27) + .35 * severity
intercept <- uniroot(function(a) mean(plogis(a + risk_score)) - .166, c(-8, 2))$root
outcome <- rbinom(n, 1, plogis(intercept + risk_score))
# Repeated visits precede any recorded one-year death in the same synthetic patient.
outcome[match(patient[repeat_visit], patient)] <- 0L

synthetic <- data.frame(
  person_id_hosp = sprintf("SYN-P%04d", patient),
  visit_occurrence_id_hosp = sprintf("SYN-V%04d", seq_len(n)),
  surgery_datetime = format(as.POSIXct("2016-01-01", tz = "UTC") +
                              (patient + 730 * repeat_visit) * 86400, "%Y-%m-%dT%H:%M:%SZ"),
  class = outcome, Age = age, Gender = sex, Hours_ER_Surgery = wait,
  Time_Window = as.integer(cut(wait, c(0, 12, 24, 36, 48, Inf), labels = FALSE)) * 12L,
  Procedure_Source = sample(c("79.05", "79.15", "79.35", "81.51", "81.52"), n, TRUE,
                            c(.005, .475, .22, .08, .22)),
  V14 = rbinom(n, 1, .106), V15 = rbinom(n, 1, .06),
  V12 = rbinom(n, 1, .023), V10 = rbinom(n, 1, .012),
  Creatinine_First = creatinine,
  Glucose_First = round(rlnorm(n, log(136) + .06 * severity, .40), 1),
  Potassium_First = round(4.25 + .25 * log(creatinine / .92) + rnorm(n, 0, .50), 2),
  Sodium_First = round(rnorm(n, 138, 3.6), 1), Leukocytes_First = leukocytes,
  Hematocrit_First = hematocrit, MCV_First = mcv,
  MCH_First = round(10 * hemoglobin / rbc, 2),
  MCHC_First = round(100 * hemoglobin / hematocrit, 2), RDW_First = rdw,
  Platelet_Mean_Volume_First = round(rnorm(n, 9, 1.4), 2),
  `Neutrophils/100_Leukocytes_First` = round(neutrophil_pct, 2),
  `Lymphocytes/100_Leukocytes_First` = round(lymphocyte_pct, 2),
  `Monocytes/100_Leukocytes_First` = round(monocyte_pct, 2),
  `Basophils/100_Leukocytes_First` = round(basophil_pct, 2),
  Neutrophils_First = round(leukocytes * neutrophil_pct / 100, 2),
  Lymphocytes_First = round(leukocytes * lymphocyte_pct / 100, 2),
  Monocytes_First = round(leukocytes * monocyte_pct / 100, 2),
  Eosinophils_First = round(rexp(n, 12), 2),
  Basophils_First = round(leukocytes * basophil_pct / 100, 2),
  INR_First = round(rlnorm(n, log(1.05), .16), 2), Hemoglobin_First = hemoglobin,
  Erythrocytes_First = rbc, Platelets_First = round(pmax(50, rnorm(n, 219, 68))),
  check.names = FALSE
)
for (feature in grep("_First$", names(synthetic), value = TRUE)) {
  synthetic[sample.int(n, if (feature == "INR_First") 60 else 25), feature] <- NA
}
differential <- c("Lymphocytes_First", "Monocytes_First", "Eosinophils_First", "Basophils_First")
synthetic[sample.int(n, 100), differential] <- NA
write.csv(synthetic[sample.int(n), ], "synthetic_data_for_model.csv", row.names = FALSE, na = "")
