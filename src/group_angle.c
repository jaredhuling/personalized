/* Weighted group lasso for the projected simplex design.
   The R caller supplies the previous solution as the starting point. */
#define R_NO_REMAP
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>
#include <string.h>

#ifndef BLAS_INT
# define BLAS_INT int
#endif
#ifndef FCONE
# define FCONE
#endif

/* R forms the individual products at double precision before summing or
   adding a second vector. Prevent fused multiply-add at those boundaries. */
static inline double product(double a, double b)
{
    volatile double value = a * b;
    return value;
}

/* A group contains the same predictor in each simplex coordinate. */
static double group_norm(const double *x, int j, int p, int d)
{
    long double squares = 0.0L;
    for (R_xlen_t col = j; col < d; col += p)
        squares += product(x[col], x[col]);
    return sqrt((double) squares);
}

static void matvec(const double *z, int m, int d, int transpose,
                   const double *b, double *out)
{
    const BLAS_INT rows = m, cols = d, inc = 1;
    const double one = 1.0, zero = 0.0;
    F77_CALL(dgemv)(transpose ? "T" : "N", &rows, &cols, &one, z, &rows,
                    b, &inc, &zero, out, &inc FCONE);
}

/* For a wide design, compute Z' (Z b) using a single scratch vector. */
static void multiply(const double *z, int m, int d, int gram,
                     const double *b, double *out, double *scratch)
{
    matvec(z, m, d, 0, b, gram ? out : scratch);
    if (!gram) matvec(z, m, d, 1, scratch, out);
}

/* Apply group soft thresholding to the gradient step. */
static void shrink(const double *u, const double *gradient, double *next,
                   double *step, int p, int d, double L, double lambda)
{
    for (int i = 0; i < d; ++i)
        next[i] = u[i] - gradient[i] / L;
    for (int j = 0; j < p; ++j) {
        double norm = group_norm(next, j, p, d);
        if (norm < DBL_MIN) norm = DBL_MIN;
        double scale = 1.0 - lambda / (L * norm);
        if (scale < 0.0) scale = 0.0;
        for (R_xlen_t col = j; col < d; col += p)
            next[col] *= scale;
    }
    for (int i = 0; i < d; ++i)
        step[i] = next[i] - u[i];
}

static double curvature_limit(double L, long double squares)
{
    return L * (double) squares * (1.0 + 1e-12);
}

/* Compare the same two sums as in the R backtracking rule. */
static int sufficient_curvature(const double *step, const double *change,
                                int d, double L)
{
    long double lhs = 0.0L, rhs = 0.0L;
    for (int i = 0; i < d; ++i) {
        lhs += product(step[i], change[i]);
        rhs += product(step[i], step[i]);
    }
    return (double) lhs <= curvature_limit(L, rhs);
}

/* Active groups use the norm of the penalized gradient. At zero, only
   the excess of the gradient norm over the penalty contributes. */
static double optimality(const double *next, const double *gradient,
                         const double *change, int p, int d, double lambda)
{
    double largest = 0.0;
    for (int j = 0; j < p; ++j) {
        const double norm = group_norm(next, j, p, d);
        long double squares = 0.0L;
        for (R_xlen_t col = j; col < d; col += p) {
            double g = gradient[col] + change[col];
            if (norm > 0.0) g += product(lambda, next[col] / norm);
            squares += product(g, g);
        }
        double residual = sqrt((double) squares);
        if (norm == 0.0) residual -= lambda;
        if (!R_FINITE(residual))
            Rf_error("Non-finite group lasso optimality residual");
        if (residual > largest) largest = residual;
    }
    return largest;
}

/* For a proposed step s, only the columns where s is nonzero contribute
   to Zs. The line search needs ||Zs||^2. One active coefficient can rule
   out convergence when its KKT residual exceeds thresh. Always use the full
   product near a decision boundary and before returning a solution. */
enum trial { FULL_CHECK, BACKTRACK, NEXT_ITERATION };

static enum trial check_step(const double *z, int m, int d, int p,
                             const double *step, const double *next,
                             const double *gradient, double *buf,
                             double L, double lambda, double thresh)
{
    double l1 = 0.0, largest = 0.0;
    long double squares = 0.0L;
    int index = -1, count = 0;
    /* Leave room to square and sum all coordinates of a KKT residual. */
    const double safe = sqrt(DBL_MAX) / (4.0 * d);
    for (int j = 0; j < d; ++j) {
        if (!(fabs(gradient[j]) < safe && fabs(next[j]) < safe)) return FULL_CHECK;
        if (step[j] == 0.0) continue;
        ++count;
        l1 += fabs(step[j]);
        squares += product(step[j], step[j]);
        if (next[j] != 0.0 && fabs(step[j]) > largest) {
            index = j;
            largest = fabs(step[j]);
        }
    }
    if (index < 0) return FULL_CHECK;

    /* L bounds the squared norm of each column of Z. For G = Z'Z,
       |(G s)_j| <= L ||s||_1 and |s'G s| <= L ||s||_1^2. Allow for
       rounding in both matrix products and the final sums. */
    const double bound = L * l1;
    const double quadratic = bound * l1;
    if (!(bound < safe && lambda < safe && L >= sqrt(DBL_MIN) &&
          quadratic > sqrt(DBL_MIN) && quadratic < sqrt(DBL_MAX))) return FULL_CHECK;
    const double guard = 64.0 * DBL_EPSILON * (m + (double) d);
    const double limit = curvature_limit(L, squares);
    const double margin = guard * quadratic;

    /* BLAS is preferable once many columns contribute. */
    if (count > d / 8) {
        matvec(z, m, d, 0, step, buf);
    } else {
        memset(buf, 0, (size_t) m * sizeof(double));
        for (int j = 0; j < d; ++j) {
            if (step[j] == 0.0) continue;
            const double *col = z + (R_xlen_t) j * m;
            for (int i = 0; i < m; ++i)
                buf[i] += col[i] * step[j];
        }
    }
    double curve = 0.0;
    for (int i = 0; i < m; ++i) curve += buf[i] * buf[i];
    if (curve > limit + margin) return BACKTRACK;
    if (!(curve < limit - margin)) return FULL_CHECK;

    const double norm = group_norm(next, index % p, p, d);
    if (!(norm > 0.0 && R_FINITE(norm))) return FULL_CHECK;
    const double *col = z + (R_xlen_t) index * m;
    double delta = 0.0;
    for (int i = 0; i < m; ++i) delta += col[i] * buf[i];
    double residual = gradient[index] + delta + product(lambda, next[index] / norm);
    double slack = guard * (bound + fabs(gradient[index]) + lambda);
    if (fabs(residual) > thresh + slack + sqrt(DBL_MIN)) return NEXT_ITERATION;
    return FULL_CHECK;
}

SEXP C_angle_solve(SEXP matrix, SEXP use_gram, SEXP predictors,
                   SEXP score, SEXP start, SEXP curvature, SEXP penalty,
                   SEXP tolerance, SEXP limit)
{
    if (!Rf_isMatrix(matrix) || TYPEOF(matrix) != REALSXP ||
        TYPEOF(score) != REALSXP || TYPEOF(start) != REALSXP)
        Rf_error("Expected a numeric group lasso design and vectors");
    const int m = Rf_nrows(matrix), d = Rf_ncols(matrix);
    const int p = Rf_asInteger(predictors), gram = Rf_asLogical(use_gram);
    const int maxit = Rf_asInteger(limit);
    const double lambda = Rf_asReal(penalty), thresh = Rf_asReal(tolerance);
    double L = Rf_asReal(curvature);
    if (p < 1 || m < 1 || d < 1 || d % p != 0 || gram == NA_LOGICAL ||
        (gram && m != d) || XLENGTH(score) != d || XLENGTH(start) != d)
        Rf_error("Incompatible group lasso dimensions");
    if (!R_FINITE(L) || L <= 0.0 || !R_FINITE(lambda) || lambda <= 0.0 ||
        !R_FINITE(thresh) || thresh <= 0.0 || maxit < 1)
        Rf_error("Invalid group lasso solver controls");

    const double *z = REAL(matrix), *s = REAL(score);
    const size_t bytes = (size_t) d * sizeof(double);
    double *u = (double *) R_alloc(d, sizeof(double));
    double *previous = (double *) R_alloc(d, sizeof(double));
    double *gradient = (double *) R_alloc(d, sizeof(double));
    double *step = (double *) R_alloc(d, sizeof(double));
    double *change = (double *) R_alloc(d, sizeof(double));
    double *scratch = gram ? NULL : (double *) R_alloc(m, sizeof(double));
    SEXP beta = PROTECT(Rf_allocVector(REALSXP, d));
    double *next = REAL(beta);
    memcpy(previous, REAL(start), bytes);
    memcpy(u, previous, bytes);
    double momentum = 1.0;
    /* A Gram product already takes a single pass. On small problems
       the extra scan of the step can cost more than the product. */
    const int screen = !gram && m >= 32 && d >= 32;

    for (int iter = 0; iter < maxit; ++iter) {
        if (iter % 16 == 0) R_CheckUserInterrupt();
        /* A full gradient allows any zero group to enter at this iteration. */
        multiply(z, m, d, gram, u, gradient, scratch);
        for (int i = 0; i < d; ++i)
            gradient[i] -= s[i];
        enum trial status;
        for (;;) {
            shrink(u, gradient, next, step, p, d, L, lambda);
            status = screen ? check_step(z, m, d, p, step, next, gradient,
                                         scratch, L, lambda, thresh) : FULL_CHECK;
            if (status == NEXT_ITERATION) break;
            if (status == FULL_CHECK) {
                multiply(z, m, d, gram, step, change, scratch);
                if (sufficient_curvature(step, change, d, L)) break;
            }
            R_CheckUserInterrupt();
            L *= 2.0;
            if (!R_FINITE(L)) Rf_error("Invalid group lasso curvature");
        }
        if (status == FULL_CHECK) {
            double error = optimality(next, gradient, change, p, d, lambda);
            if (error <= thresh) {
                SEXP result = PROTECT(Rf_allocVector(VECSXP, 3));
                SET_VECTOR_ELT(result, 0, beta);
                SET_VECTOR_ELT(result, 1, Rf_ScalarInteger(iter + 1));
                SET_VECTOR_ELT(result, 2, Rf_ScalarReal(error));
                UNPROTECT(2);
                return result;
            }
        }

        long double restart = 0.0L;
        for (int i = 0; i < d; ++i)
            restart += product(u[i] - next[i], next[i] - previous[i]);
        if ((double) restart > 0.0) momentum = 1.0;
        double t = (1.0 + sqrt(1.0 + 4.0 * product(momentum, momentum))) / 2.0;
        double factor = (momentum - 1.0) / t;
        for (int i = 0; i < d; ++i) {
            u[i] = next[i] + product(factor, next[i] - previous[i]);
            previous[i] = next[i];
        }
        momentum = t;
    }
    UNPROTECT(1);
    return R_NilValue; /* Report the failing penalty in R. */
}
