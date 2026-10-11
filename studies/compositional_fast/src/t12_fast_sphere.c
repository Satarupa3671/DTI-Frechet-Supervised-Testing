#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Utils.h>
#include <R_ext/Visibility.h>

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/*
 * Native implementation of the spherical signed-Karcher optimizer in the
 * immutable compositional legacy program.  This file deliberately changes no
 * algorithmic control: it retains the fixed-net starts, warm/positive starts,
 * iteration limits, tolerances, Armijo constant, and minimum line-search step.
 */

static double clip_unit(double x)
{
    if (x > 1.0) return 1.0;
    if (x < -1.0) return -1.0;
    return x;
}

static double vec_norm(const double *x, int p)
{
    long double answer = 0.0L;
    int j;
    for (j = 0; j < p; ++j) {
        double square = x[j] * x[j];
        answer += square;
    }
    return sqrt((double)answer);
}

static double row_dot(const double *Y, int n, int p, int i,
                      const double *mu)
{
    double answer = 0.0;
    int j;
    for (j = 0; j < p; ++j) answer += Y[i + (size_t)n * j] * mu[j];
    return answer;
}

static int sphere_exp_native(const double *mu, const double *v, int p,
                             double *answer)
{
    double radius = vec_norm(v, p);
    double norm_answer;
    int j;

    if (radius < 1e-14) {
        memcpy(answer, mu, (size_t)p * sizeof(double));
        return 1;
    }
    {
        double cs = cos(radius);
        double sn = sin(radius);
        for (j = 0; j < p; ++j)
            answer[j] = cs * mu[j] + (sn * v[j]) / radius;
    }
    norm_answer = vec_norm(answer, p);
    if (!R_FINITE(norm_answer) || norm_answer < 1e-14) return 0;
    for (j = 0; j < p; ++j) {
        answer[j] /= norm_answer;
        if (!R_FINITE(answer[j]) || answer[j] <= 0.0) return 0;
    }
    return 1;
}

/* colSums(sphere_log_matrix(mu, Y) * w), without materializing n by p logs. */
static double log_direction(const double *Y, int n, int p,
                            const double *mu, const double *w,
                            double *direction)
{
    long double accumulated[3] = {0.0L, 0.0L, 0.0L};
    int i, j;
    if (p != 3) error("The compositional sphere backend requires S^2 points.");
    for (i = 0; i < n; ++i) {
        double dot = clip_unit(row_dot(Y, n, p, i, mu));
        double theta = acos(dot);
        double factor = theta >= 1e-12 ? theta / sin(theta) : 1.0;
        for (j = 0; j < p; ++j) {
            double residual = Y[i + (size_t)n * j] - dot * mu[j];
            double scaled = residual * factor;
            double weighted = scaled * w[i];
            accumulated[j] += weighted;
        }
    }
    for (j = 0; j < p; ++j) direction[j] = (double)accumulated[j];
    return vec_norm(direction, p);
}

static double signed_objective(const double *Y, int n, int p,
                               const double *mu, const double *w)
{
    long double answer = 0.0L;
    int i;
    for (i = 0; i < n; ++i) {
        double theta = acos(clip_unit(row_dot(Y, n, p, i, mu)));
        double distance_squared = theta * theta;
        double weighted = w[i] * distance_squared;
        answer += weighted;
    }
    return (double)answer;
}

static int which_max_first(const double *x, int n)
{
    int answer = 0, i;
    for (i = 1; i < n; ++i)
        if (x[i] > x[answer]) answer = i;
    return answer;
}

static int normalize_copy(const double *x, int p, double *answer)
{
    double nrm = vec_norm(x, p);
    int j;
    if (!R_FINITE(nrm) || nrm < 1e-14) return 0;
    for (j = 0; j < p; ++j) answer[j] = x[j] / nrm;
    return 1;
}

static int positive_frechet(const double *Y, int n, int p, const double *w_in,
                            int max_iter, double tol, double *mu,
                            double *work_w, double *direction, double *candidate)
{
    long double weight_sum = 0.0L;
    int i, j, iter, imax;
    for (i = 0; i < n; ++i) {
        work_w[i] = w_in[i] > 0.0 ? w_in[i] : 0.0;
        weight_sum += work_w[i];
    }
    if (!(weight_sum > 0.0L)) return 0;
    for (i = 0; i < n; ++i) work_w[i] /= (double)weight_sum;
    imax = which_max_first(work_w, n);
    for (j = 0; j < p; ++j) mu[j] = Y[imax + (size_t)n * j];

    for (iter = 0; iter < max_iter; ++iter) {
        double dn = log_direction(Y, n, p, mu, work_w, direction);
        double step;
        int valid = 0;
        if (dn < tol) break;
        step = 1.0;
        for (;;) {
            for (j = 0; j < p; ++j) candidate[j] = step * direction[j];
            valid = sphere_exp_native(mu, candidate, p, candidate);
            if (valid || step < 1e-4) break;
            step *= 0.5;
        }
        if (!valid) break;
        memcpy(mu, candidate, (size_t)p * sizeof(double));
    }
    return 1;
}

static double descend_signed(const double *Y, int n, int p, const double *w,
                             int max_iter, double tol, double *mu,
                             double *direction, double *candidate,
                             double *step_vector)
{
    double old = signed_objective(Y, n, p, mu, w);
    int iter, j;
    for (iter = 0; iter < max_iter; ++iter) {
        double dn = log_direction(Y, n, p, mu, w, direction);
        double step;
        int accepted = 0;
        if (!R_FINITE(dn) || dn < tol) break;
        step = fmin(1.0, 0.5 / dn);
        while (step >= ldexp(1.0, -18)) {
            double value;
            for (j = 0; j < p; ++j) step_vector[j] = step * direction[j];
            if (sphere_exp_native(mu, step_vector, p, candidate)) {
                value = signed_objective(Y, n, p, candidate, w);
                double decrease = (1e-4 * step) * (dn * dn);
                if (R_FINITE(value) && value <= old - decrease) {
                    memcpy(mu, candidate, (size_t)p * sizeof(double));
                    old = value;
                    accepted = 1;
                    break;
                }
            }
            step *= 0.5;
        }
        if (!accepted) break;
        if ((iter & 31) == 31) R_CheckUserInterrupt();
    }
    return old;
}

static int matrix_nrow(SEXP x)
{
    SEXP dim = getAttrib(x, R_DimSymbol);
    return INTEGER(dim)[0];
}

static int matrix_ncol(SEXP x)
{
    SEXP dim = getAttrib(x, R_DimSymbol);
    return INTEGER(dim)[1];
}

SEXP C_t12_fast_signed_sphere(SEXP Y_sexp, SEXP w_sexp, SEXP start_sexp,
                              SEXP net_sexp, SEXP net_d2_sexp,
                              SEXP max_iter_sexp, SEXP tol_sexp)
{
    SEXP result, result_names, mu_result, diag_result, diag_names;
    const double *Y, *w_raw, *net, *net_d2 = NULL;
    double *w, *net_objective, *starts, *candidate_mu;
    double *direction, *candidate, *step_vector, *positive_w;
    double *best_mu;
    long double sum_w_accumulated = 0.0L, abs_weight_sum_accumulated = 0.0L;
    double sum_w, abs_weight_sum;
    double best_objective = R_PosInf, stationarity, best_net_objective;
    int n, p, k, max_iter, i, j, s, n_starts = 0, n_protected = 0;
    int best_net[3] = {-1, -1, -1};
    int supplied_start = start_sexp != R_NilValue;

    if (!isReal(Y_sexp) || !isMatrix(Y_sexp) ||
        !isReal(w_sexp) || !isReal(net_sexp) || !isMatrix(net_sexp))
        error("Native signed sphere optimizer received invalid input types.");
    n = matrix_nrow(Y_sexp);
    p = matrix_ncol(Y_sexp);
    k = matrix_nrow(net_sexp);
    if (n < 1 || p != 3 || XLENGTH(w_sexp) != n ||
        matrix_ncol(net_sexp) != p || k < 1)
        error("Invalid signed Frechet weights or sphere dimensions.");
    if (net_d2_sexp != R_NilValue &&
        (!isReal(net_d2_sexp) || !isMatrix(net_d2_sexp) ||
         matrix_nrow(net_d2_sexp) != n || matrix_ncol(net_d2_sexp) != k))
        error("precomputed_net_d2 has incompatible dimensions or type.");
    if (supplied_start && (!isReal(start_sexp) || XLENGTH(start_sexp) != p))
        error("start has incompatible dimensions or type.");

    max_iter = asInteger(max_iter_sexp);
    if (max_iter == NA_INTEGER || max_iter < 0)
        error("max_iter must be a nonnegative integer.");
    {
        double tol = asReal(tol_sexp);
        if (!R_FINITE(tol) || tol < 0.0)
            error("tol must be a nonnegative finite number.");
    }

    Y = REAL(Y_sexp);
    w_raw = REAL(w_sexp);
    net = REAL(net_sexp);
    if (net_d2_sexp != R_NilValue) net_d2 = REAL(net_d2_sexp);

    w = (double *)R_alloc((size_t)n, sizeof(double));
    for (i = 0; i < n; ++i) {
        if (!R_FINITE(w_raw[i])) error("Invalid signed Frechet weights.");
        sum_w_accumulated += w_raw[i];
    }
    sum_w = (double)sum_w_accumulated;
    if (fabs(sum_w) < 1e-10)
        error("Signed Frechet weights have near-zero sum.");
    for (i = 0; i < n; ++i) {
        w[i] = w_raw[i] / sum_w;
        abs_weight_sum_accumulated += fabs(w[i]);
    }
    abs_weight_sum = (double)abs_weight_sum_accumulated;

    net_objective = (double *)R_alloc((size_t)k, sizeof(double));
    for (j = 0; j < k; ++j) {
        long double value = 0.0L;
        for (i = 0; i < n; ++i) {
            double d2;
            if (net_d2) {
                d2 = net_d2[i + (size_t)n * j];
                if (!R_FINITE(d2))
                    error("precomputed_net_d2 contains nonfinite values.");
            } else {
                double dot = 0.0;
                int q;
                for (q = 0; q < p; ++q)
                    dot += Y[i + (size_t)n * q] * net[j + (size_t)k * q];
                d2 = acos(clip_unit(dot));
                d2 *= d2;
            }
            {
                double weighted = w[i] * d2;
                value += weighted;
            }
        }
        net_objective[j] = (double)value;
    }

    /* Stable first-three order(), including deterministic tie handling. */
    for (s = 0; s < 3 && s < k; ++s) {
        int chosen = -1;
        for (j = 0; j < k; ++j) {
            int already = 0, q;
            for (q = 0; q < s; ++q) if (best_net[q] == j) already = 1;
            if (!already && (chosen < 0 || net_objective[j] < net_objective[chosen]))
                chosen = j;
        }
        best_net[s] = chosen;
    }
    best_net_objective = net_objective[best_net[0]];

    /* At most 3 net + 2 positive + 1 observed starts. */
    starts = (double *)R_alloc((size_t)6 * p, sizeof(double));
    for (s = 0; s < 3 && s < k; ++s) {
        for (j = 0; j < p; ++j)
            starts[n_starts * (size_t)p + j] = net[best_net[s] + (size_t)k * j];
        ++n_starts;
    }
    direction = (double *)R_alloc((size_t)p, sizeof(double));
    candidate = (double *)R_alloc((size_t)p, sizeof(double));
    step_vector = (double *)R_alloc((size_t)p, sizeof(double));
    positive_w = (double *)R_alloc((size_t)n, sizeof(double));

    if (supplied_start) {
        if (!normalize_copy(REAL(start_sexp), p, starts + n_starts * (size_t)p))
            error("Cannot normalize a near-zero vector.");
        ++n_starts;
    } else {
        double *mu_slot = starts + n_starts * (size_t)p;
        for (i = 0; i < n; ++i) positive_w[i] = 1.0 / n;
        if (!positive_frechet(Y, n, p, positive_w, 80, 1e-11, mu_slot,
                              positive_w, direction, candidate))
            error("All weights are zero in frechet_mean_sphere.");
        ++n_starts;

        {
            int any_positive = 0;
            for (i = 0; i < n; ++i) {
                positive_w[i] = w[i] > 0.0 ? w[i] : 0.0;
                if (positive_w[i] > 0.0) any_positive = 1;
            }
            if (any_positive) {
                mu_slot = starts + n_starts * (size_t)p;
                /* Use a separate input because positive_frechet normalizes work. */
                {
                    double *positive_input =
                        (double *)R_alloc((size_t)n, sizeof(double));
                    memcpy(positive_input, positive_w, (size_t)n * sizeof(double));
                    if (!positive_frechet(Y, n, p, positive_input, 80, 1e-11,
                                          mu_slot, positive_w, direction,
                                          candidate))
                        error("All weights are zero in frechet_mean_sphere.");
                }
                ++n_starts;
            }
        }
    }

    {
        int imax = which_max_first(w, n);
        for (j = 0; j < p; ++j)
            starts[n_starts * (size_t)p + j] = Y[imax + (size_t)n * j];
        ++n_starts;
    }

    best_mu = (double *)R_alloc((size_t)p, sizeof(double));
    candidate_mu = (double *)R_alloc((size_t)p, sizeof(double));
    for (s = 0; s < n_starts; ++s) {
        double objective;
        memcpy(candidate_mu, starts + s * (size_t)p, (size_t)p * sizeof(double));
        objective = descend_signed(Y, n, p, w, max_iter, asReal(tol_sexp),
                                   candidate_mu, direction, candidate,
                                   step_vector);
        if (R_FINITE(objective) && objective < best_objective) {
            best_objective = objective;
            memcpy(best_mu, candidate_mu, (size_t)p * sizeof(double));
        }
        R_CheckUserInterrupt();
    }
    if (!R_FINITE(best_objective)) error("Signed Frechet optimization failed.");
    stationarity = log_direction(Y, n, p, best_mu, w, direction);

    mu_result = PROTECT(allocVector(REALSXP, p)); ++n_protected;
    memcpy(REAL(mu_result), best_mu, (size_t)p * sizeof(double));
    diag_result = PROTECT(allocVector(REALSXP, 5)); ++n_protected;
    REAL(diag_result)[0] = stationarity;
    REAL(diag_result)[1] = best_objective;
    REAL(diag_result)[2] = best_net_objective;
    REAL(diag_result)[3] = best_objective - best_net_objective;
    REAL(diag_result)[4] = abs_weight_sum;
    diag_names = PROTECT(allocVector(STRSXP, 5)); ++n_protected;
    SET_STRING_ELT(diag_names, 0, mkChar("stationarity_norm"));
    SET_STRING_ELT(diag_names, 1, mkChar("objective"));
    SET_STRING_ELT(diag_names, 2, mkChar("best_fixed_net_objective"));
    SET_STRING_ELT(diag_names, 3, mkChar("objective_excess_over_fixed_net"));
    SET_STRING_ELT(diag_names, 4, mkChar("absolute_weight_sum"));
    setAttrib(diag_result, R_NamesSymbol, diag_names);

    result = PROTECT(allocVector(VECSXP, 2)); ++n_protected;
    SET_VECTOR_ELT(result, 0, mu_result);
    SET_VECTOR_ELT(result, 1, diag_result);
    result_names = PROTECT(allocVector(STRSXP, 2)); ++n_protected;
    SET_STRING_ELT(result_names, 0, mkChar("mu"));
    SET_STRING_ELT(result_names, 1, mkChar("diagnostics"));
    setAttrib(result, R_NamesSymbol, result_names);
    UNPROTECT(n_protected);
    return result;
}

static const R_CallMethodDef call_methods[] = {
    {"C_t12_fast_signed_sphere", (DL_FUNC)&C_t12_fast_signed_sphere, 7},
    {NULL, NULL, 0}
};

void attribute_visible R_init_t12_fast_sphere(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
