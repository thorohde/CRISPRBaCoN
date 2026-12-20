#' Fit linear regression buffering predictions
#'
#' Fit fitness against expression for each gene pair, optionally adjusting for
#' a cell-line metadata column. The score is the negative log10 p-value of the
#' expression coefficient, with the sign of its slope. Genes with entirely zero
#' expression and pairs for which the coefficient cannot be estimated have
#' missing results.
#' The compiled implementation falls back to the slow R implementation when a
#' categorical covariate and missing values require per-pair factor handling.
#'
#' @param object A `BufferingPrediction` object.
#' @param covariate Optional name of a cell-line metadata column to adjust for.
#'   Metadata must contain a `cell_line` column for alignment with the input.
#' @param pairs Optional logical matrix selecting expression-fitness gene pairs.
#'   Rows and columns must have the expression and fitness gene names,
#'   respectively, in the same order as the object. Unselected pairs have
#'   missing results; missing values in the selection are treated as unselected.
#' @return A `LinregBufferingPrediction` object. Use [regression_results()] to
#'   retrieve score, p-value and slope matrices and the adjustment covariate.
#'   Matrix rows are expression genes and columns are fitness genes.
#' @examples
#' set.seed(42)
#' x <- matrix(rnorm(60), 20,
#'   dimnames = list(paste0("cell", 1:20), paste0("gene", 1:3)))
#' object <- BufferingPrediction(x, x)
#' result <- linear_regression(object)
#' regression_results(result)
#' top_predictions(result, pairs = 5, score = "regression")
#' @export
methods::setGeneric("linear_regression", function(
  object, covariate = NULL, pairs = NULL
) {
  methods::standardGeneric("linear_regression")
})

#' @rdname linear_regression
#' @export
methods::setMethod(
  "linear_regression",
  "BufferingPrediction",
  function(object, covariate = NULL, pairs = NULL) {
    .expression <- expression_matrix(object)
    .fitness <- fitness(object)
    if (!is.null(pairs) && (
      !is.matrix(pairs) || !is.logical(pairs) ||
        !identical(
          unname(dimnames(pairs)),
          list(colnames(.expression), colnames(.fitness))
        )
    )) {
      stop(paste0(
        "pairs must be a logical matrix with expression and fitness ",
        "gene names in order."
      ))
    }
    if (!is.null(covariate) && (
      !is.character(covariate) || length(covariate) != 1L || is.na(covariate) ||
        !all(c("cell_line", covariate) %in% names(object@cell_line_metadata))
    )) {
      stop(paste0(
        "covariate must name a column in cell-line metadata ",
        "containing cell_line."
      ))
    }
    if (!is.null(covariate)) {
      .covariate <- object@cell_line_metadata[[covariate]][
        match(rownames(.expression), object@cell_line_metadata$cell_line)
      ]
      if ((is.factor(.covariate) || is.character(.covariate)) &&
            (anyNA(.covariate) || anyNA(.expression) || anyNA(.fitness))) {
        return(linear_regression_slow(object, covariate, pairs))
      }
    }
    .adjustment <- if (is.null(covariate)) {
      matrix(1, nrow(.expression), 1)
    } else {
      .frame <- stats::model.frame(~ .covariate, na.action = stats::na.pass)
      stats::model.matrix(~ .covariate, data = .frame)
    }
    .result <- .Call(
      `_CRISPRBaCoN_linear_regression_cpp`,
      .expression, .fitness, .adjustment, pairs
    )
    .names <- list(colnames(.expression), colnames(.fitness))
    dimnames(.result$slopes) <- .names
    dimnames(.result$p_values) <- .names
    .result$scores <- -log10(.result$p_values)
    .result$scores[which(.result$slopes < 0)] <-
      -.result$scores[which(.result$slopes < 0)]
    methods::new(
      "LinregBufferingPrediction",
      expression = object@expression,
      fitness = object@fitness,
      cell_line_metadata = object@cell_line_metadata,
      gene_metadata = object@gene_metadata,
      correlations = object@correlations,
      bacon_scores = object@bacon_scores,
      regression_scores = .result$scores,
      regression_p_values = .result$p_values,
      regression_slopes = .result$slopes,
      regression_covariate = covariate
    )
  }
)

linear_regression_slow <- function(object, covariate = NULL, pairs = NULL) {
  .expression <- expression_matrix(object)
  .fitness <- fitness(object)
  if (!is.null(pairs) && (
    !is.matrix(pairs) || !is.logical(pairs) ||
      !identical(
        unname(dimnames(pairs)),
        list(colnames(.expression), colnames(.fitness))
      )
  )) {
    stop(paste0(
      "pairs must be a logical matrix with expression and fitness ",
      "gene names in order."
    ))
  }
  if (!is.null(covariate) && (
    !is.character(covariate) || length(covariate) != 1L || is.na(covariate) ||
      !all(c("cell_line", covariate) %in% names(object@cell_line_metadata))
  )) {
    stop(paste0(
      "covariate must name a column in cell-line metadata ",
      "containing cell_line."
    ))
  }
  .data <- data.frame(
    effect = numeric(nrow(.expression)),
    expression = numeric(nrow(.expression))
  )
  if (!is.null(covariate)) {
    .data[[covariate]] <- object@cell_line_metadata[[covariate]][
      match(rownames(.expression), object@cell_line_metadata$cell_line)
    ]
  }
  .formula <- stats::reformulate(
    c("expression", covariate), response = "effect"
  )
  .genes <- which(colSums(.expression != 0, na.rm = TRUE) > 0)
  .p_values <- matrix(
    NA_real_, ncol(.expression), ncol(.fitness),
    dimnames = list(colnames(.expression), colnames(.fitness))
  )
  .slopes <- .p_values

  for (.i in seq_len(ncol(.fitness))) {
    .data$effect <- .fitness[, .i]
    .selected <- if (is.null(pairs)) {
      .genes
    } else {
      .genes[which(pairs[.genes, .i])]
    }
    for (.j in .selected) {
      .data$expression <- .expression[, .j]
      .complete <- stats::complete.cases(.data)
      if (!any(.complete)) next
      if (!is.null(covariate) &&
            (is.factor(.data[[covariate]]) || is.character(.data[[covariate]])) &&
            length(unique(.data[[covariate]][.complete])) < 2L) next
      .coefficients <- summary(stats::lm(.formula, data = .data))$coefficients
      if ("expression" %in% rownames(.coefficients)) {
        .p_values[.j, .i] <- .coefficients["expression", "Pr(>|t|)"]
        .slopes[.j, .i] <- .coefficients["expression", "Estimate"]
      }
    }
  }
  .scores <- -log10(.p_values)
  .scores[which(.slopes < 0)] <- -.scores[which(.slopes < 0)]

  methods::new(
    "LinregBufferingPrediction",
    expression = object@expression,
    fitness = object@fitness,
    cell_line_metadata = object@cell_line_metadata,
    gene_metadata = object@gene_metadata,
    correlations = object@correlations,
    bacon_scores = object@bacon_scores,
    regression_scores = .scores,
    regression_p_values = .p_values,
    regression_slopes = .slopes,
    regression_covariate = covariate
  )
}
