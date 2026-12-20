#' Check sampled BaCoN scores
#'
#' Recomputes scores for sampled row and column names and compares them with
#' the corresponding values in a BaCoN matrix.
#'
#' @param cormat Correlation matrix with row and column names.
#' @param bacon_mat BaCoN matrix with matching row and column names.
#' @param cf Correction factor used to compute the BaCoN matrix.
#' @param n Number of row names and column names to sample without replacement.
#'   Defaults to 1000 or the smaller matrix dimension, whichever is less.
#'   Must not exceed the number of rows or columns of `cormat`.
#' @param na.omit Whether to omit sampled pairs where both the correlation and
#'   BaCoN score are missing. Defaults to `FALSE`.
#'
#' @returns `"Passed"` if all checked scores match, `"Failed"` if a score or
#'   missingness pattern does not match, and `"Inconclusive"` if matching
#'   missing values are not omitted or no numeric scores can be checked.
#' @examples
#' correlations <- matrix(c(0.2, -0.5, 0.8, 0.1), nrow = 2,
#'                        dimnames = list(c("gene1", "gene2"),
#'                                        c("gene3", "gene4")))
#' scores <- BaCoN(correlations, verbose = FALSE)
#' BaCoN_sanity_check(correlations, scores, n = 2)
#' @export

BaCoN_sanity_check <- function(
  cormat,
  bacon_mat,
  cf = 0.05,
  n = min(1000, nrow(cormat), ncol(cormat)),
  na.omit = FALSE
) {
  y <- sum(dim(cormat)[seq_len(2)])

  .x <- data.frame(
    expression_gene = sample(rownames(cormat), n),
    effect_gene = sample(colnames(cormat), n)
  )

  .x$cor <- purrr::map2_dbl(.x$expression_gene, .x$effect_gene, \(.g1, .g2) {
    cormat[.g1, .g2]
  })
  .x$bacon <- purrr::map2_dbl(.x$expression_gene, .x$effect_gene, \(.g1, .g2) {
    bacon_mat[.g1, .g2]
  })

  .i <- which(.x$cor >= 0)

  .x[.i, "bacon_check"] <- purrr::map2_dbl(
    .x$expression_gene[.i],
    .x$effect_gene[.i],
    \(.g1, .g2) {
      1 -
        (sum(cormat[.g1, ] > cormat[.g1, .g2] - cf, na.rm = TRUE) +
           sum(cormat[, .g2] > cormat[.g1, .g2] - cf, na.rm = TRUE)) /
          y
    }
  )

  .i <- which(.x$cor < 0)

  .x[.i, "bacon_check"] <- purrr::map2_dbl(
    .x$expression_gene[.i],
    .x$effect_gene[.i],
    \(.g1, .g2) {
      -1 +
        (sum(cormat[.g1, ] < cormat[.g1, .g2] + cf, na.rm = TRUE) +
           sum(cormat[, .g2] < cormat[.g1, .g2] + cf, na.rm = TRUE)) /
          y
    }
  )

  .missing_cor <- is.na(.x$cor)
  .missing_bacon <- is.na(.x$bacon)
  if (any(.missing_cor != .missing_bacon)) {
    return("Failed")
  }
  .checked <- !.missing_cor
  if (any(.x$bacon[.checked] != .x$bacon_check[.checked])) {
    return("Failed")
  }
  if (any(.missing_cor) && !na.omit) {
    warning(paste0(
      "The sampled pairs contain matching missing values. ",
      "Use `na.omit = TRUE` to omit them from the check."
    ))
    return("Inconclusive")
  }
  if (!any(.checked)) {
    warning("No non-missing sampled pairs are available to check.")
    return("Inconclusive")
  }
  "Passed"
}
