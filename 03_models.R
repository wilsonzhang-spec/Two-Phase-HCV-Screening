# Direction is fixed: higher anti-HCV means higher risk.
youden_cutoff <- function(y, score) {
  u <- sort(unique(score))
  stopifnot(length(u) >= 2L, all(table(y) > 0))
  cuts <- head(u, -1L) + diff(u) / 2
  sensitivity <- vapply(cuts, function(c) mean(score[y == 1] >= c), numeric(1))
  specificity <- vapply(cuts, function(c) mean(score[y == 0] < c), numeric(1))
  j <- sensitivity + specificity - 1
  # Include the two extreme rules in the maximization. If neither class is
  # discriminated, the smaller threshold wins and everyone is flagged.
  cuts <- c(-Inf, cuts, Inf)
  j <- c(0, j, 0)
  cuts[which(j >= max(j) - 1e-12)[1]]
}

fit_logistic <- function(d, vars) {
  # Fixed log1p transform of positive measurements, no outcome-based transform choice.
  formula <- reformulate(sprintf("log1p(%s)", vars), response = "R")
  warnings <- character()
  fit <- withCallingHandlers(glm(formula, data = d, family = binomial(),
                                  control = glm.control(maxit = 100)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (!fit$converged || fit$boundary || any(!is.finite(coef(fit))) || length(warnings))
    stop("Unstable logistic fit: ", paste(warnings, collapse = "; "))
  fit
}

fit_two_phase <- function(d, vars, cutoff1) {
  if (!is.finite(cutoff1)) stop("Degenerate Phase 1 rule")
  entry <- d$Alinity < cutoff1
  p2 <- d[entry, , drop = FALSE]
  # A minimal numerical safeguard, not evidence of adequate events per parameter.
  if (sum(p2$R == 1) < 5L || sum(p2$R == 0) < 5L)
    stop("Fewer than five observations of either class in Phase 2")
  fit <- fit_logistic(p2, c("Alinity", vars))
  p <- predict(fit, newdata = p2, type = "response")
  cutoff2 <- min(p[p2$R == 1])
  if (!is.finite(cutoff2) || cutoff2 <= 0 || cutoff2 >= 1)
    stop("Degenerate Phase 2 threshold")
  # Piecewise probability: smoothed observed risk among Phase 1 alerts,
  # logistic risk among Phase 2 entrants. Never use the ranking score as a probability.
  prob1 <- (sum(d$R[!entry]) + .5) / (sum(!entry) + 1)
  list(fit = fit, cutoff1 = cutoff1, cutoff2 = cutoff2, prob1 = prob1,
       n2 = nrow(p2), events2 = sum(p2$R), vars = vars)
}

apply_two_phase <- function(object, d) {
  first <- d$Alinity >= object$cutoff1
  p2 <- rep(NA_real_, nrow(d))
  if (any(!first))
    p2[!first] <- predict(object$fit, newdata = d[!first, , drop = FALSE], type = "response")
  second <- rep(FALSE, nrow(d))
  second[!first] <- p2[!first] >= object$cutoff2
  # Phase 1 alerts rank above every Phase 2 case, regardless of probability.
  # The value 2 is intentional and is not a probability.
  data.frame(ID = d$ID, R = d$R, stage1 = first, stage2_alert = second,
             probability2 = p2, probability = ifelse(first, object$prob1, p2),
             score = ifelse(first, 2, p2), alert = first | second)
}

apply_baseline <- function(fit, cutoff1, d) {
  data.frame(ID = d$ID, R = d$R, score = d$Alinity,
             probability = predict(fit, newdata = d, type = "response"),
             alert = d$Alinity >= cutoff1)
}

metrics <- function(y, score, alert, probability = NULL, intervals = FALSE) {
  stopifnot(length(y) == length(score), length(y) == length(alert),
            !anyNA(y), all(is.finite(score)), !anyNA(alert))
  tp <- sum(y == 1 & alert); tn <- sum(y == 0 & !alert)
  fp <- sum(y == 0 & alert); fn <- sum(y == 1 & !alert)
  ratio <- function(a, b) if (b == 0) NA_real_ else a/b
  counts <- list(sensitivity = c(tp, tp+fn), specificity = c(tn, tn+fp),
                 ppv = c(tp, tp+fp), npv = c(tn, tn+fn),
                 accuracy = c(tp+tn, length(y)))
  robin <- pROC::roc(y, score, levels = c(0,1), direction = "<", quiet = TRUE)
  ans <- c(n = length(y), positive = sum(y), TP = tp, TN = tn, FP = fp, FN = fn,
           AUC = as.numeric(pROC::auc(robin)),
           vapply(counts, function(v) ratio(v[1],v[2]), numeric(1)))
  if (!is.null(probability)) {
    stopifnot(length(probability) == length(y), all(is.finite(probability)),
              all(probability >= 0 & probability <= 1))
    p <- pmin(pmax(probability, 1e-8), 1-1e-8)
    ans <- c(ans, Brier = mean((probability-y)^2),
             log_loss = -mean(y*log(p)+(1-y)*log1p(-p)))
  }
  if (intervals) {
    ci <- as.numeric(pROC::ci.auc(robin, method = "delong"))
    ans <- c(ans, AUC_lower = ci[1], AUC_upper = ci[3])
    for (nm in names(counts)) {
      v <- counts[[nm]]
      ci <- if (v[2]) binom.test(v[1],v[2])$conf.int else c(NA_real_,NA_real_)
      ans <- c(ans, setNames(as.numeric(ci), paste0(nm, c("_lower","_upper"))))
    }
  }
  as.data.frame(as.list(ans))
}
