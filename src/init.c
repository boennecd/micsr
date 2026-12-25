#include <R.h>
#include <Rinternals.h>
#include <R_ext/Visibility.h>
#include <R_ext/RS.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* .C calls */
extern void qfc (double *, double *, int *, int *, double *, double *, int *, double *, double * , int *, double *);

/* .Call calls */
extern SEXP _micsr_count_integrals(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _micsr_gauss_laguerre(SEXP);
extern SEXP _micsr_pbnorm(SEXP, SEXP, SEXP);
extern SEXP _micsr_pbnorm0(SEXP, SEXP, SEXP);
extern SEXP _micsr_ptnorm(SEXP, SEXP);
extern SEXP _micsr_ptnorm0(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _micsr_ptnormv(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP _micsr_punorm(SEXP);
extern SEXP _micsr_punorm0(SEXP);

/* .Fortran calls */
extern void F77_NAME(gausq2)(void *, void *, void *, void *, void *);
extern void F77_NAME(mybnorm)(void *, void *, void *, void *, void *);
extern void F77_NAME(mytnorm)(void *, void *, void *, void *, void *, void *);
extern void F77_NAME(myunorm)(void *, void *, void *);


static const R_FortranMethodDef FortranEntries[] = {
  {"gausq2", (DL_FUNC) &F77_NAME(gausq2), 5},
  {"mybnorm", (DL_FUNC) &F77_NAME(mybnorm), 5},
  {"mytnorm", (DL_FUNC) &F77_NAME(mytnorm), 6},
  {"myunorm", (DL_FUNC) &F77_NAME(myunorm), 3},
  {NULL, NULL, 0}
};

static const R_CMethodDef CEntries[] = {
  {"qfc", (DL_FUNC) &qfc, 11},
  {NULL, NULL, 0}
};

static const R_CallMethodDef CallEntries[] = {
    {"_micsr_count_integrals", (DL_FUNC) &_micsr_count_integrals, 12},
    {"_micsr_gauss_laguerre",  (DL_FUNC) &_micsr_gauss_laguerre,   1},
    {"_micsr_pbnorm",          (DL_FUNC) &_micsr_pbnorm,           3},
    {"_micsr_pbnorm0",         (DL_FUNC) &_micsr_pbnorm0,          3},
    {"_micsr_ptnorm",          (DL_FUNC) &_micsr_ptnorm,           2},
    {"_micsr_ptnorm0",         (DL_FUNC) &_micsr_ptnorm0,          6},
    {"_micsr_ptnormv",         (DL_FUNC) &_micsr_ptnormv,          6},
    {"_micsr_punorm",          (DL_FUNC) &_micsr_punorm,           1},
    {"_micsr_punorm0",         (DL_FUNC) &_micsr_punorm0,          1},
    {NULL, NULL, 0}
};

void attribute_visible R_init_micsr(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, CallEntries, FortranEntries, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
