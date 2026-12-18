/* Interaction columns are ordered by simplex coordinate, then predictor. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Applic.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <math.h>
#include <string.h>

static void check_design(SEXP x, SEXP v, int intercept)
{
    if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) ||
        TYPEOF(v) != REALSXP || !Rf_isMatrix(v) ||
        Rf_nrows(x) != Rf_nrows(v) || Rf_nrows(x) < 1 ||
        Rf_ncols(x) < 1 || Rf_ncols(v) < 1 || intercept == NA_LOGICAL ||
        Rf_ncols(x) > INT_MAX / Rf_ncols(v) - intercept)
        Rf_error("Incompatible angle design dimensions");
}

/* Dense scalar losses and held-out predictions use the unprojected design. */
SEXP C_angle_design(SEXP x, SEXP v, SEXP include_main)
{
    const int intercept = Rf_asLogical(include_main);
    check_design(x, v, intercept);
    const int n = Rf_nrows(x), p = Rf_ncols(x), q = Rf_ncols(v);
    SEXP design = PROTECT(Rf_allocMatrix(REALSXP, n, (p + intercept) * q));
    double *out = REAL(design);
    const double *vertex = REAL(v);
    for (int j = 0; j < q; ++j, vertex += n) {
        R_CheckUserInterrupt();
        if (intercept) {
            memcpy(out, vertex, (size_t) n * sizeof(double));
            out += n;
        }
        const double *col = REAL(x);
        for (int k = 0; k < p; ++k, col += n, out += n)
            for (int i = 0; i < n; ++i)
                out[i] = col[i] * vertex[i];
    }
    UNPROTECT(1);
    return design;
}

/* Match colSums(x^2), including the rounding of each product. */
static double sum_squares(const double *x, int n)
{
    long double sum = 0.0L;
    for (int i = 0; i < n; ++i) {
        volatile double square = x[i] * x[i];
        sum += square;
    }
    return (double) sum;
}

/* Use the same least squares routine as .lm.fit. Each batch of weighted
   interactions is projected onto the treatment main effects. Only the
   residuals and coefficients are retained for the regularization path. */
SEXP C_angle_project(SEXP x, SEXP main, SEXP center, SEXP tolerance)
{
    check_design(x, main, 0);
    int n = Rf_nrows(x), q = Rf_ncols(main);
    const int p = Rf_ncols(x), d = p * q;
    double tol = Rf_asReal(tolerance);
    if (q > n || !R_FINITE(tol) || tol <= 0.0 ||
        (center != R_NilValue && (TYPEOF(center) != REALSXP || XLENGTH(center) != p)))
        Rf_error("Invalid angle projection");

    SEXP design = PROTECT(Rf_allocMatrix(REALSXP, n, d));
    SEXP adjust = PROTECT(Rf_allocMatrix(REALSXP, q, d));
    SEXP scale = PROTECT(Rf_allocVector(REALSXP, center == R_NilValue ? 0 : p));

    /* Target 128 KiB per buffer, with at least four columns per main
       effect to spread the cost of the QR factorization across responses.
       No buffer needs more columns than the original predictor matrix. */
    const int width = (int) fmin(p, fmax(4.0 * q, 16384 / n));
    double *block = (double *) R_alloc((size_t) n * width, sizeof(double));
    double *effects = (double *) R_alloc((size_t) n * width, sizeof(double));
    double *qr = (double *) R_alloc((size_t) n * q, sizeof(double));
    double *aux = (double *) R_alloc(q, sizeof(double));
    double *work = (double *) R_alloc((size_t) 2 * q, sizeof(double));
    int *pivot = (int *) R_alloc(q, sizeof(int));

    const double *data = REAL(x), *vertex = REAL(main);
    const double *means = center == R_NilValue ? NULL : REAL(center);
    double *scales = REAL(scale);
    if (means) {
        for (int k = 0; k < p; ++k) {
            if (k % 256 == 0) R_CheckUserInterrupt();
            const double *col = data + (R_xlen_t) n * k;
            for (int i = 0; i < n; ++i) block[i] = col[i] - means[k];
            scales[k] = sqrt(sum_squares(block, n) / (n - 1));
            if (scales[k] == 0.0) scales[k] = 1.0;
        }
    }

    double curvature = 0.0;
    for (int first = 0; first < d; ) {
        R_CheckUserInterrupt();
        int count = d - first < width ? d - first : width;
        for (int j = 0; j < count; ++j) {
            const int k = (first + j) % p;
            const double *col = data + (R_xlen_t) n * k;
            const double *v = vertex + (R_xlen_t) n * ((first + j) / p);
            double *out = block + (R_xlen_t) n * j;
            if (means) {
                for (int i = 0; i < n; ++i)
                    out[i] = ((col[i] - means[k]) / scales[k]) * v[i];
            } else {
                for (int i = 0; i < n; ++i)
                    out[i] = col[i] * v[i];
            }
            for (int i = 0; i < n; ++i)
                if (!R_FINITE(out[i])) Rf_error("NA/NaN/Inf in 'y'");
        }
        memcpy(qr, vertex, (size_t) n * q * sizeof(double));
        for (int j = 0; j < q; ++j) pivot[j] = j + 1;
        double *resid = REAL(design) + (R_xlen_t) n * first;
        double *coef = REAL(adjust) + (R_xlen_t) q * first;
        int rank;
        F77_CALL(dqrls)(qr, &n, &q, block, &count, &tol, coef, resid, effects,
                        &rank, pivot, aux, work);
        if (rank < q) Rf_error("Treatment main effects are not identifiable");
        for (int j = 0; j < count; ++j) {
            double norm = sum_squares(resid + (R_xlen_t) n * j, n);
            if (norm > curvature) curvature = norm;
        }
        first += count;
    }
    SEXP result = PROTECT(Rf_allocVector(VECSXP, 4));
    SET_VECTOR_ELT(result, 0, design);
    SET_VECTOR_ELT(result, 1, adjust);
    SET_VECTOR_ELT(result, 2, Rf_ScalarReal(curvature));
    SET_VECTOR_ELT(result, 3, scale);
    UNPROTECT(4);
    return result;
}
