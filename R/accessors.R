#' Access buffering prediction data and results
#'
#' @param object A `BufferingPrediction` object.
#' @return The requested matrix, or `NULL` for results not yet computed.
#' @examples
#' x <- matrix(1:12, 4,
#'   dimnames = list(paste0("cell", 1:4), paste0("gene", 1:3)))
#' object <- BufferingPrediction(x, x)
#' expression_matrix(object)
#' fitness(object)
#' bacon_scores(object)
#' object <- correlate(object)
#' correlations(object)
#' @export
methods::setGeneric("expression_matrix", function(object) {
  methods::standardGeneric("expression_matrix")
})

#' @rdname expression_matrix
#' @export
methods::setMethod(
  "expression_matrix",
  "BufferingPrediction",
  function(object) t(SummarizedExperiment::assay(object@expression))
)

#' @rdname expression_matrix
#' @export
methods::setGeneric("original_expression", function(object) {
  methods::standardGeneric("original_expression")
})

#' @rdname expression_matrix
#' @export
methods::setMethod(
  "original_expression",
  "BufferingPrediction",
  function(object) t(SummarizedExperiment::assay(object@expression, "original"))
)

#' @rdname expression_matrix
#' @export
methods::setGeneric("fitness", function(object) {
  methods::standardGeneric("fitness")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("fitness", "BufferingPrediction", function(object) {
  t(SummarizedExperiment::assay(object@fitness))
})

#' @rdname expression_matrix
#' @export
methods::setGeneric("correlations", function(object) {
  methods::standardGeneric("correlations")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("correlations", "BufferingPrediction", function(object) {
  object@correlations
})

#' @rdname expression_matrix
#' @export
methods::setGeneric("bacon_scores", function(object) {
  methods::standardGeneric("bacon_scores")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("bacon_scores", "BufferingPrediction", function(object) {
  object@bacon_scores
})

#' @rdname expression_matrix
#' @return `regression_results()` returns a list with `scores`, `p_values`,
#'   `slopes`, and `covariate`. The matrices have expression genes in rows and
#'   fitness genes in columns; `covariate` is the adjustment column name or
#'   `NULL` if no adjustment was used.
#' @export
methods::setGeneric("regression_results", function(object) {
  methods::standardGeneric("regression_results")
})

#' @rdname expression_matrix
#' @export
methods::setMethod("regression_results", "LinregBufferingPrediction", function(
  object
) {
  list(
    scores = object@regression_scores,
    p_values = object@regression_p_values,
    slopes = object@regression_slopes,
    covariate = object@regression_covariate
  )
})
