test_that("linear regression matches lm with aligned covariates", {
  set.seed(12)
  cells <- paste0("cell", 1:12)
  expression <- matrix(rnorm(24), 12, dimnames = list(cells, c("A", "B")))
  effect <- matrix(rnorm(24), 12, dimnames = list(cells, c("A", "B")))
  metadata <- data.frame(cell_line = rev(cells), lineage = rep(c("x", "y"), 6))
  object <- BufferingPrediction(
    expression, effect, cell_line_metadata = metadata
  )

  for (covariate in list(NULL, "lineage")) {
    result <- linear_regression(object, covariate = covariate)
    adjustment <- metadata$lineage[match(cells, metadata$cell_line)]
    model <- if (is.null(covariate)) {
      summary(lm(effect[, 1] ~ expression[, 2]))
    } else {
      summary(lm(effect[, 1] ~ expression[, 2] + adjustment))
    }
    slope <- model$coefficients["expression[, 2]", "Estimate"]
    p_value <- model$coefficients["expression[, 2]", "Pr(>|t|)"]
    expect_s4_class(result, "LinregBufferingPrediction")
    expect_equal(result@regression_slopes["B", "A"], slope)
    expect_equal(result@regression_p_values["B", "A"], p_value)
    expect_equal(
      result@regression_scores["B", "A"], sign(slope) * -log10(p_value)
    )
    expect_identical(result@regression_covariate, covariate)
  }
})

test_that("regression respects pair masks and ranks ties by reference", {
  set.seed(21)
  x <- matrix(
    rnorm(30), 10, dimnames = list(paste0("cell", 1:10), c("A", "B", "C"))
  )
  object <- BufferingPrediction(x, x)
  pairs <- matrix(FALSE, 3, 3, dimnames = list(colnames(x), colnames(x)))
  pairs[1:2, 3] <- TRUE
  result <- linear_regression(object, pairs = pairs)
  expect_equal(sum(!is.na(result@regression_scores)), 2)
  expect_true(all(is.na(result@regression_scores[!pairs])))

  result@regression_scores[1:2, 3] <- 2
  reference <- matrix(0, 3, 3, dimnames = dimnames(pairs))
  reference[1:2, 3] <- c(0.1, 0.8)
  ranked <- top_predictions(
    result, pairs = 1, score = "regression", reference_correlations = reference
  )
  expect_identical(ranked$expression_gene, c("B", "A"))
  expect_equal(ranked$reference_correlation, c(0.8, 0.1))
  expect_error(
    top_predictions(object, score = "regression"), "linear_regression"
  )
})

test_that("fast regression matches the slow implementation", {
  set.seed(42)
  cells <- paste0("cell", 1:24)
  genes <- paste0("gene", 1:4)
  expression <- matrix(rnorm(96), 24, 4, dimnames = list(cells, genes))
  effect <- matrix(rnorm(96), 24, 4, dimnames = list(cells, genes))
  expression[1, 1] <- NA_real_
  expression[, 3] <- 0
  expression[, 4] <- 1
  effect[2, 1] <- NA_real_
  metadata <- data.frame(
    cell_line = rev(cells), numeric = rnorm(24),
    lineage = factor(rep(c("a", "b", "c"), 8))
  )
  metadata$numeric[3] <- NA_real_
  metadata$lineage[4] <- NA
  object <- BufferingPrediction(
    expression, effect, cell_line_metadata = metadata
  )
  pairs <- matrix(TRUE, 4, 4, dimnames = list(genes, genes))
  pairs[1, 2] <- FALSE
  pairs[2, 3] <- NA

  for (covariate in list(NULL, "numeric", "lineage")) {
    for (selection in list(NULL, pairs)) {
      fast <- linear_regression(object, covariate, selection)
      slow <- linear_regression_slow(object, covariate, selection)
      expect_equal(regression_results(fast), regression_results(slow))
    }
  }
})

test_that("regression retains usable pairs when others cannot be fitted", {
  cells <- paste0("cell", 1:6)
  genes <- c("A", "B")
  expression <- matrix(
    c(1, 2, NA, NA, NA, NA, 1, 2, 4, 3, 6, 5),
    6, dimnames = list(cells, genes)
  )
  effect <- matrix(
    c(NA, NA, 3, 4, 5, 6, 6, 4, 3, 5, 1, 2),
    6, dimnames = list(cells, genes)
  )
  metadata <- data.frame(
    cell_line = cells, group = c("a", "a", "a", "b", "a", "b")
  )
  object <- BufferingPrediction(expression, effect, cell_line_metadata = metadata)
  pairs <- matrix(TRUE, 2, 2, dimnames = list(genes, genes))

  for (covariate in list(NULL, "group")) {
    result <- suppressWarnings(regression_results(
      linear_regression(object, covariate = covariate, pairs = pairs)
    ))
    for (name in c("slopes", "p_values", "scores")) {
      expect_true(is.na(result[[name]]["A", "A"]))
      expect_true(is.finite(result[[name]]["B", "B"]))
      if (!is.null(covariate)) expect_true(is.na(result[[name]]["A", "B"]))
    }
  }
})
