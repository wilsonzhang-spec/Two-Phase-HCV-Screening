source("01_data.R")
source("02_imputation.R")
source("03_models.R")
source("04_evaluate.R")
stopifnot(requireNamespace("ranger", quietly = TRUE),
          requireNamespace("pROC", quietly = TRUE))

smoke <- Sys.getenv("SMOKE_TEST", "0") == "1"
out <- if (smoke) "outputs_smoke" else "outputs"
dir.create(out, showWarnings = FALSE)
trees <- if (smoke) 30L else 300L
iterations <- if (smoke) 1L else 5L
d <- read_demo()
dev <- d[d$cohort == "development", , drop = FALSE]
write_table(describe_development(dev), "development_description", out)
cv <- run_cv(dev, trees, iterations, out)
message("Selected on development CV: ", cv$model)

# Refit only the selected candidate on all development observations.
imp <- fit_imputer(dev, trees, iterations, seed = 91000L)
train <- imp$data
cut1 <- youden_cutoff(train$R, train$Alinity)
selected <- fit_two_phase(train, candidate_markers[[cv$model]], cut1)
baseline <- fit_logistic(train, "Alinity")

# Store the exact locked analysis objects before accessing holdout outcomes.
# The imputer contains synthetic training data; generated objects stay local.
saveRDS(list(imputer = imp, primary = selected, baseline = baseline,
             model = cv$model), file.path(out, "locked_model.rds"))
write_table(data.frame(model = cv$model, cutoff1 = selected$cutoff1,
    cutoff2 = selected$cutoff2, probability1 = selected$prob1,
    phase2_development_n = selected$n2, phase2_development_events = selected$events2,
    trees = trees, iterations = iterations), "locked_thresholds", out)
write_table(data.frame(term = names(coef(selected$fit)), estimate = unname(coef(selected$fit))),
            "locked_coefficients", out)
write_table(data.frame(term = names(coef(baseline)), estimate = unname(coef(baseline))),
            "baseline_coefficients", out)

results <- lapply(c("test","temporal"), function(cohort_name) {
  message("Evaluating locked model on ", cohort_name)
  val <- d[d$cohort == cohort_name, , drop = FALSE]
  stopifnot(!length(intersect(dev$ID,val$ID)))
  val <- apply_imputer(imp, val)
  evaluate_locked(val, selected, baseline, out)
})
for (nm in names(results[[1]])) {
  x <- do.call(rbind, lapply(results, function(z) z[[nm]]))
  write_table(x, nm, out)
}
a <- audit_data(d)
write_table(a$counts, "cohort_counts", out)
write_table(a$missing, "missingness", out)
capture.output(sessionInfo(), file = file.path(out,"session_info.txt"))
Sys.setenv(RESULT_DIR = out, FIGURE_DIR = file.path(out,"figures"))
source("05_visualization.R")
message("Complete. Outputs: ", out)
