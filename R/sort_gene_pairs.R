#' Sort genes within pairs
#'
#' Creates consistently ordered gene-pair strings from two gene vectors or
#' from a vector of existing pair strings.
#'
#' @param g1,g2 Gene vectors of equal length. Supply these together instead
#'   of `pairs`.
#' @param sep Separator used in the output pairs.
#' @param pairs Character vector of gene-pair strings. Supply this instead of
#'   `g1` and `g2`.
#' @param pair_sep Separator used in the input pair strings.
#' @param invert Whether to sort genes in descending rather than ascending
#' order.
#'
#' @returns A character vector of sorted gene-pair strings.
#' @examples
#' sort_gene_pairs(c("B", "A"), c("A", "C"))
#' sort_gene_pairs(pairs = c("B;A", "C;A"))
#' @export

sort_gene_pairs <- function(
  g1,
  g2,
  sep = ";",
  pairs,
  pair_sep = ";",
  invert = FALSE
) {
  stopifnot("invert needs to be logical." = is.logical(invert))

  if (!missing(pairs)) {
    stopifnot(
      "Provide either pairs or g1 and g2." = missing(g1) && missing(g2)
    )
    .split <- strsplit(pairs, split = pair_sep, perl = TRUE)
    .empty <- !is.na(pairs) & pairs == ""
    .trailing <- !is.na(pairs) & grepl(paste0("(?:", pair_sep, ")$"), pairs, perl = TRUE)
    .split[.empty] <- list("")
    .split[.trailing & !.empty] <- lapply(.split[.trailing & !.empty], c, "")
    g1 <- vapply(.split, `[`, character(1), 1)
    g2 <- vapply(.split, `[`, character(1), 2)
  } else {
    stopifnot(
      "Both g1 and g2 are required." = !missing(g1) && !missing(g2),
      "g1 and g2 have to be of equal length!" = length(g1) == length(g2)
    )
  }

  switch(
    as.character(invert),
    "TRUE" = paste(pmax(g1, g2), pmin(g1, g2), sep = sep),
    "FALSE" = paste(pmin(g1, g2), pmax(g1, g2), sep = sep)
  )
}
