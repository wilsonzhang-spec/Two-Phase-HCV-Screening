# Train on observed targets only. Keep the order of every fitted forest so
# new records can be processed using the same sequence without refitting.
fit_imputer <- function(d, trees = 300L, iterations = 5L, seed = 2026L) {
  x <- d[predictors]
  missing <- is.na(x)
  med <- vapply(x, median, numeric(1), na.rm = TRUE)
  stopifnot(all(is.finite(med)))
  for (v in predictors) x[[v]][missing[, v]] <- med[[v]]
  order_markers <- markers[order(colSums(missing[, markers, drop = FALSE]), markers)]
  models <- vector("list", iterations)
  for (i in seq_len(iterations)) {
    models[[i]] <- setNames(vector("list", length(markers)), order_markers)
    for (j in seq_along(order_markers)) {
      v <- order_markers[j]
      other <- setdiff(predictors, v)
      obs <- !missing[, v]
      stopifnot(sum(obs) >= 10L)
      # Fit even when this training marker is complete: it may be absent later.
      if (length(unique(x[[v]][obs])) < 2L) {
        model <- list(constant = med[[v]])
      } else {
        model <- ranger::ranger(x = x[obs, other, drop = FALSE],
                                y = x[[v]][obs], num.trees = trees,
                                min.node.size = 5L, num.threads = 1L,
                                seed = seed + 100L * i + j)
      }
      models[[i]][[v]] <- model
      if (any(!obs)) {
        x[[v]][!obs] <- if (is.null(model$constant))
          predict(model, data = x[!obs, other, drop = FALSE])$predictions else model$constant
      }
    }
  }
  stopifnot(!anyNA(x), all(as.matrix(x)[!missing] == as.matrix(d[predictors])[!missing]))
  d[predictors] <- x
  list(data = d, medians = med, order = order_markers, models = models)
}

apply_imputer <- function(object, d) {
  x <- d[predictors]
  missing <- is.na(x)
  for (v in predictors) x[[v]][missing[, v]] <- object$medians[[v]]
  for (stage in object$models) {
    for (v in object$order) {
      ix <- missing[, v]
      if (!any(ix)) next
      model <- stage[[v]]
      other <- setdiff(predictors, v)
      x[[v]][ix] <- if (is.null(model$constant))
        predict(model, data = x[ix, other, drop = FALSE])$predictions else model$constant
    }
  }
  stopifnot(!anyNA(x), all(as.matrix(x)[!missing] == as.matrix(d[predictors])[!missing]))
  d[predictors] <- x
  d
}
