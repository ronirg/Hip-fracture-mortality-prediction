# Run 01_classification.R first in the same session. Uses its patient-level splits.
library(tableone)

table1_data <- d
table1_data$class <- factor(d$class, levels = 0:1,
                            labels = c("Alive at one year", "Died within one year"))
table1_data$Gender <- factor(d$Gender, levels = 1:2, labels = c("Male", "Female"))
table1_data$Age_over_85 <- factor(ifelse(d$Age > 85, "Yes", "No"), levels = c("No", "Yes"))
variables <- append(c(predictors, "Time_Window"), "Age_over_85", after = 1L)
categorical <- c("Age_over_85", "Gender", "Procedure_Source", "Time_Window",
                 "V14", "V15", "V12", "V10")
for (name in c("overall", names(split_rows))) {
  rows <- if (name == "overall") seq_len(nrow(d)) else split_rows[[name]]
  sample <- table1_data[rows, ]
  # Use Fisher's exact test for sparse 2 x 2 tables, as in the paper workflow.
  exact <- categorical[vapply(categorical, function(variable) {
    counts <- table(droplevels(factor(sample[[variable]])), sample$class)
    identical(dim(counts), c(2L, 2L)) && all(rowSums(counts) > 0) &&
      all(colSums(counts) > 0) &&
      any(outer(rowSums(counts), colSums(counts)) / sum(counts) < 5)
  }, logical(1))]
  table1 <- CreateTableOne(vars = variables, strata = "class", data = sample,
                           factorVars = categorical, addOverall = TRUE, smd = FALSE,
                           testNonNormal = wilcox.test, argsNonNormal = list(exact = FALSE))
  display <- print(table1, nonnormal = setdiff(variables, categorical), exact = exact,
                   showAllLevels = TRUE, missing = TRUE, noSpaces = TRUE, printToggle = FALSE)
  write.csv(data.frame(Variable = rownames(display), display, check.names = FALSE),
            file.path("outputs", paste0("table1_", name, ".csv")), row.names = FALSE)
}
