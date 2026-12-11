#' CRISPRBaCoN: Predict Gene Buffering
#'
#' Compute balanced correlation networks from gene expression and fitness data
#' using [BaCoN()] to help predict gene buffering relationships.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom purrr imap
#' @importFrom Rcpp evalCpp
#' @useDynLib CRISPRBaCoN, .registration = TRUE
#' @importFrom purrr map
#' @importFrom purrr map_dbl
#' @importFrom purrr map_int
#' @importFrom purrr map_lgl
#' @importFrom purrr set_names
#' @importFrom stats cor
#' @importFrom stringr str_glue
#' @importFrom stringr str_split_i
## usethis namespace: end
NULL
