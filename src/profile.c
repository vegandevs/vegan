#include <R.h>
#include <Rinternals.h>
#include <float.h>
#include <math.h>

/* Neumaier summation keeps the rounding error small even when many
 * terms of opposite sign nearly cancel. */
static double add(double sum, double x, double *correction)
{
    double t = sum + x;
    *correction += fabs(sum) >= fabs(x) ? (sum - t) + x : (x - t) + sum;
    return t;
}

/* Weighted column means and their rounding tolerances. The weights
 * have already been checked and normalised by .comparisonWeights. */
SEXP do_profileMeans(SEXP X, SEXP weights)
{
    int n = nrows(X), p = ncols(X);
    if (!isReal(X) || !isReal(weights) || length(weights) != n)
        error("invalid profile matrix or weights");
    const double *w = REAL(weights);
    double total = 0, correction = 0;
    for (int i = 0; i < n; i++)
        total = add(total, w[i], &correction);
    total += correction;
    SEXP ans = PROTECT(allocMatrix(REALSXP, 2, p));
    double *out = REAL(ans);
    for (int j = 0; j < p; j++) {
        const double *x = REAL(X) + (R_xlen_t) j * n;
        double lo = R_PosInf, hi = R_NegInf;
        for (int i = 0; i < n; i++) {
            if (w[i] == 0)
                continue;
            if (!R_FINITE(x[i]))
                error("non-finite model-matrix value in comparison profile");
            if (x[i] < lo) lo = x[i];
            if (x[i] > hi) hi = x[i];
        }
        if (lo == hi) {
            out[2*j] = lo;
            out[2*j + 1] = 0;
            continue;
        }
        /* Remove a common offset without increasing any magnitude.
         * This keeps small differences between large means detectable. */
        double offset = lo > 0 ? lo : hi < 0 ? hi : 0;
        double sum = 0, scale = 0;
        correction = 0;
        for (int i = 0; i < n; i++) {
            if (w[i] == 0)
                continue;
            double term = w[i] * (x[i] - offset);
            sum = add(sum, term, &correction);
            scale += fabs(term);
        }
        double mean = offset + (sum + correction) / total;
        /* Allow for weight normalisation, products and summation, plus
         * the final rounding when restoring a nonzero offset. */
        double tol = 8 * DBL_EPSILON * scale / total;
        if (offset != 0)
            tol += 0.5 * DBL_EPSILON * fabs(mean);
        out[2*j] = mean;
        out[2*j + 1] = tol;
    }
    UNPROTECT(1);
    return ans;
}
