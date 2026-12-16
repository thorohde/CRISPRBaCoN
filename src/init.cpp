#include <Rcpp.h>
#include <R_ext/Rdynload.h>

RcppExport SEXP _CRISPRBaCoN_bacon_cpp(SEXP input, SEXP cf);
RcppExport SEXP _CRISPRBaCoN_linear_regression_cpp(SEXP expression, SEXP fitness, SEXP adjustment, SEXP pairs);

static const R_CallMethodDef CallEntries[] = {
  {"_CRISPRBaCoN_bacon_cpp", (DL_FUNC) &_CRISPRBaCoN_bacon_cpp, 2},
  {"_CRISPRBaCoN_linear_regression_cpp", (DL_FUNC) &_CRISPRBaCoN_linear_regression_cpp, 4},
  {NULL, NULL, 0}
};

RcppExport void R_init_CRISPRBaCoN(DllInfo *dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
