#' Rank buffering predictions
#'
#' @param object A `BufferingPrediction` object with computed BaCoN scores.
#' @param pairs Requested number of predictions. All pairs tied at the score
#'   cutoff are included, so the result may contain more than this number.
#' @param score Score to rank: `"BaCoN"` (default), `"correlation"`, or
#'   `"regression"` for a `LinregBufferingPrediction`.
#' @param reference_correlations Optional reference correlation matrix, aligned
#'   by gene names and used to break score ties. Missing values rank last. For
#'   corrected analyses, this can be the uncorrected correlation matrix. When
#'   omitted, object correlations are used to break ties.
#' @return A data frame of ranked positive-scoring gene pairs. `correlation`
#'   contains object correlations and `reference_correlation` contains reference
#'   correlations, or missing values when no reference was supplied.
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
methods::setGeneric("top_predictions", function(
  object, pairs = 10000, reference_correlations = NULL, score = "BaCoN"
) {
  methods::standardGeneric("top_predictions")
})

#' @rdname top_predictions
#' @export
methods::setMethod(
  "top_predictions",
  "BufferingPrediction",
  function(
    object, pairs = 10000, reference_correlations = NULL, score = "BaCoN"
  ) {
    score <- match.arg(score, c("BaCoN", "correlation", "regression"))
    .scores <- switch(score,
      BaCoN = object@bacon_scores,
      correlation = object@correlations,
      regression = if (methods::is(object, "LinregBufferingPrediction")) {
        object@regression_scores
      } else {
        NULL
      }
    )
    if (is.null(.scores)) {
      stop(if (score == "BaCoN") {
        "BaCoN scores have not been computed; call BaCoN() first."
      } else if (score == "correlation") {
        "Correlations have not been computed; call correlate() first."
      } else {
        paste0(
          "Regression scores have not been computed; ",
          "call linear_regression() first."
        )
      })
    }

    .indices <- which(!is.na(.scores) & .scores > 0, arr.ind = TRUE)
    .correlations <- if (is.null(object@correlations)) {
      rep(NA_real_, nrow(.indices))
    } else {
      object@correlations[.indices]
    }
    .reference <- rep(NA_real_, nrow(.indices))
    if (!is.null(reference_correlations)) {
      .rows <- match(
        rownames(.scores)[.indices[, 1]], rownames(reference_correlations)
      )
      .cols <- match(
        colnames(.scores)[.indices[, 2]], colnames(reference_correlations)
      )
      .matched <- !is.na(.rows) & !is.na(.cols)
      .reference[.matched] <- reference_correlations[
        cbind(.rows[.matched], .cols[.matched])
      ]
    }
    .tie_breaker <- if (is.null(reference_correlations)) {
      .correlations
    } else {
      .reference
    }
    .order <- order(
      -.scores[.indices], -.tie_breaker, seq_len(nrow(.indices)), na.last = TRUE
    )
    .selected <- utils::head(.order, pairs)
    if (length(.selected) > 0) {
      .cutoff <- .scores[.indices][utils::tail(.selected, 1)]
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
      reference_correlation = .reference[.order],
      rank = seq_len(nrow(.indices))
    )
  }
)
