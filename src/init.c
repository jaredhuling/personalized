#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern SEXP C_angle_design(SEXP, SEXP, SEXP);
extern SEXP C_angle_project(SEXP, SEXP, SEXP, SEXP);
extern SEXP C_angle_solve(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef call_methods[] = {
    {"C_angle_design", (DL_FUNC) &C_angle_design, 3},
    {"C_angle_project", (DL_FUNC) &C_angle_project, 4},
    {"C_angle_solve", (DL_FUNC) &C_angle_solve, 9},
    {NULL, NULL, 0}
};

void attribute_visible R_init_personalized(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
