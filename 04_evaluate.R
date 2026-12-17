write_table <- function(x, name, out) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}

run_cv <- function(dev, trees, iterations, out) {
  fold <- stratified_folds(dev$R)
  all_predictions <- list()
  all_metrics <- list()
  status <- list()
  for (k in seq_len(5L)) {
    message("Development CV fold ", k, "/5")
    tr <- dev[fold != k, , drop = FALSE]
    va <- dev[fold == k, , drop = FALSE]
    stopifnot(!length(intersect(tr$ID, va$ID)))
    imp <- fit_imputer(tr, trees, iterations, 31000L + k * 1000L)
    tr <- imp$data
    va <- apply_imputer(imp, va)
    cut1 <- youden_cutoff(tr$R, tr$Alinity)
    for (nm in names(candidate_markers)) {
      key <- paste(k, nm, sep = ":")
      obj <- tryCatch(fit_two_phase(tr, candidate_markers[[nm]], cut1),
                      error = function(e) e)
      ok <- !inherits(obj, "error")
      p <- if (ok) tryCatch(apply_two_phase(obj, va), error = function(e) e) else obj
      if (inherits(p, "error")) ok <- FALSE
      if (ok) {
        m <- tryCatch(metrics(p$R, p$score, p$alert, p$probability), error = function(e) e)
        if (inherits(m, "error")) {
          ok <- FALSE
          p <- m
        }
      }
      status[[key]] <- data.frame(fold = k, model = nm, eligible = ok,
        reason = if (ok) "OK" else conditionMessage(p),
        development_n = nrow(tr), validation_n = nrow(va),
        cutoff1 = cut1, cutoff2 = if (ok) obj$cutoff2 else NA_real_,
        phase2_development_n = if (ok) obj$n2 else NA_integer_,
        phase2_development_events = if (ok) obj$events2 else NA_integer_)
      if (!ok) next
      all_predictions[[key]] <- cbind(fold = k, model = nm, p)
      all_metrics[[key]] <- cbind(fold = k, model = nm, m)
    }
  }
  status <- do.call(rbind, status)
  write_table(status, "cv_fit_status", out)
  if (!length(all_predictions)) stop("No candidate fit succeeded; see cv_fit_status.csv")
  pred <- do.call(rbind, all_predictions)
  fm <- do.call(rbind, all_metrics)
  write_table(fm, "cv_fold_metrics", out)
  write_table(pred, "cv_oof_predictions", out)
  summary <- do.call(rbind, lapply(names(candidate_markers), function(nm) {
    p <- pred[pred$model == nm, , drop = FALSE]
    s <- fm[fm$model == nm, , drop = FALSE]
    eligible <- nrow(s) == 5L && nrow(p) == nrow(dev) &&
      !anyDuplicated(p$ID) && setequal(p$ID, dev$ID) &&
      all(p$R == dev$R[match(p$ID, dev$ID)])
    data.frame(model = nm, marker_count = length(candidate_markers[[nm]]),
      valid_folds = nrow(s), eligible = eligible,
      FN = if (eligible) sum(s$FN) else NA_real_,
      sensitivity = if (eligible) sum(s$TP)/sum(s$TP+s$FN) else NA_real_,
      specificity = if (eligible) sum(s$TN)/sum(s$TN+s$FP) else NA_real_,
      mean_fold_AUC = if (eligible) mean(s$AUC) else NA_real_,
      sd_fold_AUC = if (eligible) sd(s$AUC) else NA_real_,
      Brier = if (eligible) mean((p$probability-p$R)^2) else NA_real_)
  }))
  # Selection is based exclusively on development OOF results. Favor fewer
  # missed cases first; ties favor fewer markers and then higher specificity.
  summary <- summary[order(!summary$eligible, summary$FN, summary$marker_count,
                          -summary$specificity, -summary$mean_fold_AUC,
                          summary$Brier, summary$model, na.last = TRUE), ]
  summary$selected <- FALSE
  if (any(summary$eligible)) summary$selected[which(summary$eligible)[1]] <- TRUE
  write_table(summary, "cv_selection", out)
  if (!any(summary$selected)) stop("No candidate passed all five folds; see cv_selection.csv")
  list(model = summary$model[summary$selected], summary = summary)
}

roc_points <- function(y, score) {
  o <- order(score, decreasing = TRUE)
  y <- y[o]; s <- score[o]
  last <- c(which(diff(s) != 0), length(s))
  data.frame(fpr = c(0, cumsum(y == 0)[last]/sum(y == 0)),
             tpr = c(0, cumsum(y == 1)[last]/sum(y == 1)))
}

calibration_bins <- function(y, p, groups = 5L) {
  # Quantile cutpoints; identical predictions stay in the same bin.
  q <- unique(as.numeric(quantile(p, seq(0,1,length.out = groups+1L), type = 7)))
  g <- if (length(q) < 2L) rep(1L,length(p)) else
    cut(p, breaks = q, include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(sort(unique(g)), function(i) {
    ix <- g == i
    ci <- binom.test(sum(y[ix]), sum(ix))$conf.int
    data.frame(bin = i, n = sum(ix), mean_probability = mean(p[ix]),
               observed_fraction = mean(y[ix]), lower = ci[1], upper = ci[2])
  }))
}

calibration_stats <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-8), 1-1e-8))
  # These are evaluation-only summaries, not recalibration of predictions.
  safe <- function(formula) {
    warned <- FALSE
    f <- tryCatch(withCallingHandlers(glm(formula, family = binomial()),
      warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") }),
      error = function(e) NULL)
    if (is.null(f) || warned || !f$converged || f$boundary ||
        any(!is.finite(coef(f)))) return(NULL)
    f
  }
  a <- safe(y ~ 1 + offset(lp))
  b <- safe(y ~ lp)
  data.frame(mean_probability = mean(p), observed_fraction = mean(y),
             intercept = if (is.null(a)) NA_real_ else unname(coef(a)[1]),
             slope = if (is.null(b)) NA_real_ else unname(coef(b)[2]))
}

compare_auc <- function(y, a, b) {
  # Paired DeLong comparison: a is the two-phase ranking, b the raw anti-HCV.
  ra <- pROC::roc(y, a, levels = c(0,1), direction = "<", quiet = TRUE)
  rb <- pROC::roc(y, b, levels = c(0,1), direction = "<", quiet = TRUE)
  diff <- as.numeric(pROC::auc(ra) - pROC::auc(rb))
  test <- tryCatch(pROC::roc.test(ra, rb, paired = TRUE, method = "delong"),
                   error = function(e) NULL)
  ci <- if (is.null(test) || is.null(test$conf.int)) c(NA_real_, NA_real_) else
    as.numeric(test$conf.int)[1:2]
  data.frame(AUC_difference = diff, lower = ci[1], upper = ci[2],
             p_value = if (is.null(test)) NA_real_ else test$p.value)
}

evaluate_locked <- function(d, object, basefit, out) {
  name <- d$cohort[1]
  two <- apply_two_phase(object, d)
  base <- apply_baseline(basefit, object$cutoff1, d)
  stopifnot(identical(two$ID, base$ID))
  evaluated <- list("Anti-HCV alone" = base, "Two-phase" = two)
  performances <- rocs <- bins <- cal <- list()
  for (nm in names(evaluated)) {
    p <- evaluated[[nm]]
    performances[[nm]] <- cbind(cohort = name, model = nm,
      metrics(p$R,p$score,p$alert,p$probability,intervals = TRUE))
    rocs[[nm]] <- cbind(cohort = name, model = nm, roc_points(p$R,p$score))
    bins[[nm]] <- cbind(cohort = name, model = nm, calibration_bins(p$R,p$probability))
    cal[[nm]] <- cbind(cohort = name, model = nm, calibration_stats(p$R,p$probability))
  }
  step <- ifelse(two$stage1,"Phase 1 alert",
                 ifelse(two$stage2_alert,"Phase 2 alert","No alert"))
  flow <- as.data.frame(table(stage = factor(step, levels = c("Phase 1 alert","Phase 2 alert","No alert")),
                              R = factor(two$R, levels = 0:1)), stringsAsFactors = FALSE)
  names(flow)[3] <- "n"
  entry <- !two$stage1
  conditional <- if (any(entry) && length(unique(two$R[entry])) == 2L) {
    cbind(cohort = name, metrics(two$R[entry], two$probability2[entry],
       two$stage2_alert[entry], two$probability2[entry], intervals = TRUE))
  } else data.frame()
  detail <- cbind(cohort = name, Alinity = d$Alinity, two)
  list(metrics = do.call(rbind, performances), roc = do.call(rbind, rocs),
       bins = do.call(rbind, bins), calibration = do.call(rbind, cal),
       comparison = cbind(cohort = name, compare_auc(two$R,two$score,base$score)),
       flow = cbind(cohort = name, flow), conditional = conditional, detail = detail)
}
