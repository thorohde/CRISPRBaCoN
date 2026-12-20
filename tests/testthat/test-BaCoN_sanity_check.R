test_that("BaCoN sanity check detects incorrect and missing scores", {
  correlations <- matrix(0.2, 1, 1, dimnames = list("a", "b"))
  scores <- BaCoN(correlations, verbose = FALSE)

  expect_identical(BaCoN_sanity_check(correlations, scores), "Passed")
  expect_identical(BaCoN_sanity_check(correlations, scores + 1), "Failed")
  scores[1, 1] <- NA_real_
  expect_identical(BaCoN_sanity_check(correlations, scores), "Failed")
  expect_identical(BaCoN_sanity_check(scores, correlations), "Failed")
})

test_that("BaCoN sanity check handles matching missing pairs", {
  correlations <- matrix(
    c(0.2, 0.3, 0.4, NA_real_),
    nrow = 2,
    dimnames = list(c("a", "b"), c("c", "d"))
  )
  scores <- BaCoN(correlations, verbose = FALSE)

  set.seed(42)
  expect_warning(
    expect_identical(BaCoN_sanity_check(correlations, scores), "Inconclusive"),
    "Use `na.omit = TRUE`"
  )
  set.seed(42)
  expect_identical(
    BaCoN_sanity_check(correlations, scores, na.omit = TRUE), "Passed"
  )
})

test_that("BaCoN sanity check warns when no numeric pairs can be checked", {
  correlations <- matrix(NA_real_, 1, 1, dimnames = list("a", "b"))
  expect_warning(
    expect_identical(
      BaCoN_sanity_check(correlations, correlations, na.omit = TRUE),
      "Inconclusive"
    ),
    "No non-missing sampled pairs are available to check"
  )
})
