#' Rank buffering predictions
#'
#' @param object A `BufferingPrediction` object with computed BaCoN scores.
#' @param pairs Requested number of predictions. All pairs tied at the score
#'   cutoff are included, so the result may contain more than this number.
#' @return A data frame of ranked positive-scoring gene pairs with correlations.
#'   Use [annotate_predictions()] to add annotations and an FDR estimate.
#' @examples
#' set.seed(42)
#' measurements <- matrix(
#' rnorm(50 * 4),
#'   nrow = 50,
#'   dimnames = list(
#'     paste0("cell", 1:50),
#'     paste0("gene", 1:4)
#'   )
#' )
#' prediction <- BufferingPrediction(measurements, measurements)
#' prediction <- correlate(prediction)
#' prediction <- BaCoN(prediction, verbose = FALSE)
#' top_predictions(prediction, pairs = 5)
#' @export
methods::setGeneric("top_predictions", function(object, pairs = 10000) {
  methods::standardGeneric("top_predictions")
})

#' @rdname top_predictions
#' @export
methods::setMethod(
  "top_predictions",
  "BufferingPrediction",
  function(object, pairs = 10000) {
    if (is.null(object@bacon_scores)) {
      stop("BaCoN scores have not been computed; call BaCoN() first.")
    }

    .scores <- object@bacon_scores
    .indices <- which(!is.na(.scores) & .scores > 0, arr.ind = TRUE)
    .correlations <- if (is.null(object@correlations)) {
      rep(NA_real_, nrow(.indices))
    } else {
      object@correlations[.indices]
    }
    .order <- order(.scores[.indices], .correlations, decreasing = TRUE)
    .selected <- head(.order, pairs)
    if (length(.selected) > 0) {
      .cutoff <- .scores[.indices][tail(.selected, 1)]
      .order <- .order[.scores[.indices][.order] >= .cutoff]
    } else {
      .order <- .selected
    }
    .indices <- .indices[.order, , drop = FALSE]

    data.frame(
      expression_gene = rownames(.scores)[.indices[, 1]],
      fitness_gene = colnames(.scores)[.indices[, 2]],
      score = .scores[.indices],
      correlation = .correlations[.order],
      rank = seq_len(nrow(.indices))
    )
  }
)
