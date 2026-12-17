markers <- c("AFU", "ALP", "ALT", "AST", "DBIL", "GGT", "TBA", "TBIL")
predictors <- c("Alinity", markers)
candidate_markers <- c(as.list(markers), combn(markers, 2, simplify = FALSE))
names(candidate_markers) <- vapply(candidate_markers, function(x)
  paste(c("Anti-HCV", x), collapse = " + "), character(1))

read_demo <- function(path = "synthetic_data.csv") {
  d <- read.csv(path, na.strings = c("", "NA"), stringsAsFactors = FALSE)
  stopifnot(all(c("ID", "cohort", "R", predictors) %in% names(d)),
            !anyNA(d$ID), !anyDuplicated(d$ID), all(nzchar(d$ID)),
            all(d$cohort %in% c("development", "test", "temporal")),
            all(d$R %in% 0:1), all(is.finite(d$Alinity)), all(d$Alinity > 0))
  for (v in predictors) {
    stopifnot(is.numeric(d[[v]]), all(is.na(d[[v]]) | (is.finite(d[[v]]) & d[[v]] > 0)))
  }
  stopifnot(all(table(d$cohort, d$R) > 0))
  d
}

stratified_folds <- function(y, k = 5L, seed = 2026L) {
  set.seed(seed)
  stopifnot(all(table(y) >= k))
  fold <- integer(length(y))
  for (cl in 0:1) {
    ix <- which(y == cl)
    fold[ix] <- sample(rep(seq_len(k), length.out = length(ix)))
  }
  fold
}

audit_data <- function(d) {
  counts <- do.call(rbind, lapply(split(d, d$cohort), function(x)
    data.frame(cohort = x$cohort[1], n = nrow(x), positive = sum(x$R),
               negative = sum(x$R == 0))))
  # Once the model has been locked, export missingness for all cohorts.
  miss <- do.call(rbind, lapply(split(d, d$cohort), function(x)
    data.frame(cohort = x$cohort[1], variable = predictors,
               missing = colSums(is.na(x[predictors])),
               fraction = colMeans(is.na(x[predictors])))))
  list(counts = counts, missing = miss)
}

describe_development <- function(d) {
  do.call(rbind, lapply(0:1, function(cl) do.call(rbind, lapply(predictors, function(v) {
    x <- d[d$R == cl, v]
    data.frame(R = cl, variable = v, observed = sum(!is.na(x)), missing = sum(is.na(x)),
               median = median(x, na.rm = TRUE), q25 = unname(quantile(x, .25, na.rm = TRUE)),
               q75 = unname(quantile(x, .75, na.rm = TRUE)))
  }))))
}
