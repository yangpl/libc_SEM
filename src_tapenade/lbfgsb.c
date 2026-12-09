/* Standalone L-BFGS-B-style optimizer, C99, no BLAS/LAPACK dependency.
 *
 * The limited-memory Hessian is represented by signed rank-one updates:
 * B = theta I + sum_j sign[j] u[j] u[j]^T.
 * Replaying at most m BFGS updates builds these 2m columns. This permits
 * an exact piecewise quadratic Cauchy search and a reduced-space CG solve
 * without allocating a dense n-by-n matrix.
 */
#include "lbfgsb.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct { double time; int index; } breakpoint;

typedef struct {
    int n, m, count, rank;
    double theta;
    double *s, *y, *u;
    double *g, *oldg, *trialg, *trialx, *d, *z, *bz;
    double *cg_r, *cg_p, *cg_bp, *step;
    long double *ud, *uz;
    unsigned char *free_var;
    breakpoint *breaks;
} workspace;

static double dot(int n, const double *a, const double *b)
{
    long double value = 0.0L;
    for (int i = 0; i < n; ++i) value += (long double)a[i] * b[i];
    return (double)value;
}

static double lo_at(const double *lower, int i)
{ return lower ? lower[i] : -INFINITY; }
static double hi_at(const double *upper, int i)
{ return upper ? upper[i] : INFINITY; }
static double clip(double x, double lo, double hi)
{ return fmax(lo, fmin(hi, x)); }

static int finite_fg(int n, double f, const double *g)
{
    if (!isfinite(f)) return 0;
    for (int i = 0; i < n; ++i) if (!isfinite(g[i])) return 0;
    return 1;
}

static double projected_norm(int n, const double *x, const double *g,
                             const double *lower, const double *upper)
{
    double norm = 0.0;
    for (int i = 0; i < n; ++i) {
        double gi = g[i];
        if (gi < 0.0) gi = fmax(gi, x[i] - hi_at(upper, i));
        else gi = fmin(gi, x[i] - lo_at(lower, i));
        norm = fmax(norm, fabs(gi));
    }
    return norm;
}

static void *array_alloc(size_t count, size_t size)
{
    if (count > SIZE_MAX / size) return NULL;
    return calloc(count, size);
}

static int allocate_workspace(workspace *w, int n, int m)
{
    memset(w, 0, sizeof(*w));
    w->n = n;
    w->m = m;
    if ((size_t)n > SIZE_MAX / (size_t)m / 2) return 0;
    size_t nm = (size_t)n * (size_t)m;
    w->s = array_alloc(nm, sizeof(double));
    w->y = array_alloc(nm, sizeof(double));
    w->u = array_alloc(2 * nm, sizeof(double));
    w->g = array_alloc((size_t)n, 11 * sizeof(double));
    w->ud = array_alloc((size_t)m, 4 * sizeof(long double));
    w->free_var = array_alloc((size_t)n, sizeof(unsigned char));
    w->breaks = array_alloc((size_t)n, sizeof(breakpoint));
    if (!w->s || !w->y || !w->u || !w->g || !w->ud ||
        !w->free_var || !w->breaks) return 0;
    w->oldg = w->g + n;
    w->trialg = w->oldg + n;
    w->trialx = w->trialg + n;
    w->d = w->trialx + n;
    w->z = w->d + n;
    w->bz = w->z + n;
    w->cg_r = w->bz + n;
    w->cg_p = w->cg_r + n;
    w->cg_bp = w->cg_p + n;
    w->step = w->cg_bp + n;
    w->uz = w->ud + 2 * (size_t)m;
    return 1;
}

static void free_workspace(workspace *w)
{
    free(w->s); free(w->y); free(w->u); free(w->g);
    free(w->ud); free(w->free_var); free(w->breaks);
}

static void hessian_product(const workspace *w, const double *v, double *bv)
{
    int n = w->n;
    for (int i = 0; i < n; ++i) bv[i] = w->theta * v[i];
    for (int j = 0; j < w->rank; ++j) {
        const double *u = w->u + (size_t)j * n;
        double uv = dot(n, u, v) * ((j % 2) ? 1.0 : -1.0);
        for (int i = 0; i < n; ++i) bv[i] += uv * u[i];
    }
}

static int build_hessian(workspace *w)
{
    int n = w->n;
    w->rank = 0;
    w->theta = 1.0;
    if (!w->count) return 1;
    const double *lasts = w->s + (size_t)(w->count - 1) * n;
    const double *lasty = w->y + (size_t)(w->count - 1) * n;
    w->theta = dot(n, lasty, lasty) / dot(n, lasts, lasty);
    if (!isfinite(w->theta) || w->theta <= 0.0) return 0;
    for (int k = 0; k < w->count; ++k) {
        const double *s = w->s + (size_t)k * n;
        const double *y = w->y + (size_t)k * n;
        hessian_product(w, s, w->bz);
        double sbs = dot(n, s, w->bz), sy = dot(n, s, y);
        if (!(sbs > 0.0) || !isfinite(sbs) || !(sy > 0.0)) return 0;
        double *uneg = w->u + (size_t)w->rank * n;
        double *upos = uneg + n;
        double a = 1.0 / sqrt(sbs), b = 1.0 / sqrt(sy);
        for (int i = 0; i < n; ++i) {
            uneg[i] = w->bz[i] * a;
            upos[i] = y[i] * b;
            if (!isfinite(uneg[i]) || !isfinite(upos[i])) return 0;
        }
        w->rank += 2;
    }
    return 1;
}

static int compare_breakpoints(const void *a, const void *b)
{
    const breakpoint *aa = a, *bb = b;
    return (aa->time > bb->time) - (aa->time < bb->time);
}

/* Find the first local minimum of q(P[x-t*g]-x). Maintain the projections
 * U^T d and U^T z as each variable hits a bound: O(n*m + n*log(n)). */
static int cauchy_point(workspace *w, const double *x,
                        const double *lower, const double *upper)
{
    int n = w->n, nb = 0;
    long double d2 = 0.0L, gd = 0.0L, dz = 0.0L, t = 0.0L;
    for (int i = 0; i < n; ++i) {
        double d = -w->g[i], lo = lo_at(lower, i), hi = hi_at(upper, i);
        if ((d < 0.0 && x[i] <= lo) || (d > 0.0 && x[i] >= hi)) d = 0.0;
        w->d[i] = d;
        d2 += (long double)d * d;
        gd += (long double)w->g[i] * d;
        double hit = INFINITY;
        if (d < 0.0 && isfinite(lo)) hit = (lo - x[i]) / d;
        if (d > 0.0 && isfinite(hi)) hit = (hi - x[i]) / d;
        if (isfinite(hit)) w->breaks[nb++] = (breakpoint){hit, i};
    }
    qsort(w->breaks, (size_t)nb, sizeof(breakpoint), compare_breakpoints);
    for (int j = 0; j < w->rank; ++j) {
        w->ud[j] = dot(n, w->u + (size_t)j * n, w->d);
        w->uz[j] = 0.0L;
    }
    int next = 0;
    while (d2 > 0.0L) {
        long double deriv = gd + w->theta * dz, curv = w->theta * d2;
        for (int j = 0; j < w->rank; ++j) {
            int sign = (j % 2) ? 1 : -1;
            deriv += sign * w->uz[j] * w->ud[j];
            curv += sign * w->ud[j] * w->ud[j];
        }
        if (deriv >= 0.0L) break;
        if (!(curv > 0.0L) || !isfinite(curv)) return 0;
        long double optimum = -deriv / curv;
        long double interval = next < nb ? (long double)w->breaks[next].time - t : INFINITY;
        if (optimum < interval || next == nb) { t += optimum; break; }
        t += interval;
        dz += interval * d2;
        for (int j = 0; j < w->rank; ++j) w->uz[j] += interval * w->ud[j];
        /* Process coincident breakpoints together. */
        double hit = w->breaks[next].time;
        do {
            int i = w->breaks[next++].index;
            double d = w->d[i];
            d2 -= (long double)d * d;
            gd -= (long double)w->g[i] * d;
            dz -= t * d * d;
            for (int j = 0; j < w->rank; ++j)
                w->ud[j] -= (long double)w->u[(size_t)j * n + i] * d;
            w->d[i] = 0.0;
        } while (next < nb && w->breaks[next].time == hit);
    }
    for (int i = 0; i < n; ++i) {
        double lo = lo_at(lower, i), hi = hi_at(upper, i);
        long double candidate = (long double)x[i] - t * w->g[i];
        w->trialx[i] = clip((double)candidate, lo, hi);
    }
    /* Set reached endpoints exactly, avoiding roundoff in x-t*g. */
    for (int k = 0; k < next; ++k) {
        int i = w->breaks[k].index;
        w->trialx[i] = w->g[i] > 0.0 ? lo_at(lower, i) : hi_at(upper, i);
    }
    for (int i = 0; i < n; ++i) {
        w->z[i] = w->trialx[i] - x[i];
        w->free_var[i] = w->trialx[i] > lo_at(lower, i) &&
                         w->trialx[i] < hi_at(upper, i);
        if (!isfinite(w->z[i])) return 0;
    }
    return 1;
}

/* Solve B_FF p = -(g+B*z)_F by CG. B_FF is a scaled identity plus at
 * most 2m rank-one terms, so exact arithmetic needs at most 2m+1 steps.
 * Extra iterations accommodate roundoff. Truncate p at the first bound. */
static void subspace_minimize(workspace *w, const double *x,
                               const double *lower, const double *upper)
{
    int n = w->n;
    hessian_product(w, w->z, w->bz);
    for (int i = 0; i < n; ++i) {
        w->cg_r[i] = w->free_var[i] ? -w->g[i] - w->bz[i] : 0.0;
        w->cg_p[i] = w->cg_r[i];
        w->step[i] = 0.0;
    }
    double rr = dot(n, w->cg_r, w->cg_r), initial_rr = rr;
    int limit = w->rank * 2 + 10;
    if (limit > n) limit = n;
    for (int k = 0; k < limit && rr > initial_rr * 1e-20 && rr > DBL_MIN; ++k) {
        hessian_product(w, w->cg_p, w->cg_bp);
        for (int i = 0; i < n; ++i) if (!w->free_var[i]) w->cg_bp[i] = 0.0;
        double curvature = dot(n, w->cg_p, w->cg_bp);
        if (!(curvature > 0.0) || !isfinite(curvature)) break;
        double alpha = rr / curvature;
        for (int i = 0; i < n; ++i) {
            w->step[i] += alpha * w->cg_p[i];
            w->cg_r[i] -= alpha * w->cg_bp[i];
        }
        double new_rr = dot(n, w->cg_r, w->cg_r);
        double beta = new_rr / rr;
        for (int i = 0; i < n; ++i) w->cg_p[i] = w->cg_r[i] + beta * w->cg_p[i];
        rr = new_rr;
    }
    double alpha = 1.0;
    for (int i = 0; i < n; ++i) {
        double xc = w->trialx[i], p = w->step[i];
        if (p > 0.0) alpha = fmin(alpha, (hi_at(upper, i) - xc) / p);
        if (p < 0.0) alpha = fmin(alpha, (lo_at(lower, i) - xc) / p);
    }
    for (int i = 0; i < n; ++i) {
        double target = clip(w->trialx[i] + alpha * w->step[i],
                             lo_at(lower, i), hi_at(upper, i));
        w->d[i] = target - x[i];
    }
    /* Roundoff or an incomplete CG solve must not destroy descent. */
    if (!(dot(n, w->g, w->d) < 0.0)) memcpy(w->d, w->z, (size_t)n * sizeof(double));
}

/* Bracket and bisect for strong Wolfe (c1=1e-4, c2=0.9). A feasible
 * endpoint satisfying Armijo is also accepted when a bound prevents Wolfe.
 * Return 1 on success, 0 on search failure, -1 on evaluation budget. */
static int line_search(workspace *w, const double *x, const double *lower,
                       const double *upper, double f, lbfgsb_objective objective,
                       void *context, const lbfgsb_options *o, lbfgsb_result *r,
                       double *new_f, double *accepted_alpha, int *nls)
{
    int n = w->n;
    double slope0 = dot(n, w->g, w->d), max_step = INFINITY;
    if (!(slope0 < 0.0) || !isfinite(slope0)) return 0;
    for (int i = 0; i < n; ++i) {
        if (w->d[i] > 0.0) max_step = fmin(max_step, (hi_at(upper, i) - x[i]) / w->d[i]);
        if (w->d[i] < 0.0) max_step = fmin(max_step, (lo_at(lower, i) - x[i]) / w->d[i]);
    }
    if (!(max_step > 0.0)) return 0;
    double a = fmin(1.0, max_step), prev_a = 0.0, prev_f = f;
    double low = 0.0, high = 0.0, flow = f;
    int bracketed = 0;
    for (int trial = 0; trial < o->maxls; ++trial) {
        if (r->nfev >= o->maxfun) return -1;
        int changed = 0;
        for (int i = 0; i < n; ++i) {
            w->trialx[i] = clip(x[i] + a * w->d[i], lo_at(lower, i), hi_at(upper, i));
            if (w->trialx[i] != x[i]) changed = 1;
        }
        if (!changed) return 0;
        double fa = objective(n, w->trialx, w->trialg, context);
        ++r->nfev;
        int valid = finite_fg(n, fa, w->trialg);
        double slope = valid ? dot(n, w->trialg, w->d) : NAN;
        int armijo = valid && fa <= f + 1e-4 * a * slope0;
        if (armijo && (fabs(slope) <= -0.9 * slope0 ||
                       (a == max_step && slope < 0.0))) {
            *new_f = fa;
            *accepted_alpha = a;
            *nls = trial;
            return 1;
        }
        if (!bracketed) {
            if (!armijo || (trial > 0 && fa >= prev_f)) {
                low = prev_a; flow = prev_f; high = a; bracketed = 1;
            } else if (slope >= 0.0) {
                low = a; flow = fa; high = prev_a; bracketed = 1;
            } else {
                prev_a = a; prev_f = fa;
                a = fmin(2.0 * a, max_step);
                if (!isfinite(a) || a == prev_a) return 0;
                continue;
            }
        } else {
            if (!armijo || fa >= flow) high = a;
            else {
                if (slope * (high - low) >= 0.0) high = low;
                low = a; flow = fa;
            }
        }
        a = low + 0.5 * (high - low);
        if (a == low || a == high) return 0;
    }
    return 0;
}

lbfgsb_options lbfgsb_default_options(void)
{
    lbfgsb_options o = {10, 1e7 * DBL_EPSILON, 1e-5, 15000, 15000, 20, NULL, NULL};
    return o;
}

const char *lbfgsb_status_string(lbfgsb_status status)
{
    switch (status) {
    case LBFGSB_CONVERGED_GRADIENT: return "CONVERGENCE: projected gradient <= gtol";
    case LBFGSB_CONVERGED_FUNCTION: return "CONVERGENCE: relative function reduction <= ftol";
    case LBFGSB_MAX_ITERATIONS: return "STOP: iteration limit reached";
    case LBFGSB_MAX_EVALUATIONS: return "STOP: function/gradient evaluation limit reached";
    case LBFGSB_LINE_SEARCH_FAILED: return "STOP: line search failed";
    case LBFGSB_INVALID_ARGUMENT: return "ERROR: invalid argument or bounds";
    case LBFGSB_OUT_OF_MEMORY: return "ERROR: workspace allocation failed";
    case LBFGSB_NONFINITE_INITIAL: return "ERROR: nonfinite initial function or gradient";
    default: return "ERROR: unknown status";
    }
}

lbfgsb_status lbfgsb_minimize(int n, double *x, const double *lower,
                            const double *upper, lbfgsb_objective objective,
                            void *context, const lbfgsb_options *options,
                            lbfgsb_result *result)
{
    if (!result) return LBFGSB_INVALID_ARGUMENT;
    memset(result, 0, sizeof(*result));
    result->fun = NAN;
    result->projected_gradient = NAN;
    result->status = LBFGSB_INVALID_ARGUMENT;
    lbfgsb_options o = options ? *options : lbfgsb_default_options();
    if (n <= 0 || !x || !objective || o.maxcor <= 0 || o.maxcor > (INT32_MAX - 10) / 4 ||
        o.maxiter < 0 || o.maxfun < 1 || o.maxls < 1 ||
        !isfinite(o.ftol) || o.ftol < 0.0 || !isfinite(o.gtol) || o.gtol < 0.0)
        return result->status;
    for (int i = 0; i < n; ++i) {
        double lo = lo_at(lower, i), hi = hi_at(upper, i);
        if (!isfinite(x[i]) || isnan(lo) || isnan(hi) || lo > hi ||
            lo == INFINITY || hi == -INFINITY) return result->status;
    }
    workspace w;
    if (!allocate_workspace(&w, n, o.maxcor)) {
        free_workspace(&w);
        result->status = LBFGSB_OUT_OF_MEMORY;
        return result->status;
    }
    for (int i = 0; i < n; ++i) x[i] = clip(x[i], lo_at(lower, i), hi_at(upper, i));
    double f = objective(n, x, w.g, context);
    result->nfev = 1;
    result->fun = f;
    if (!finite_fg(n, f, w.g)) {
        result->status = LBFGSB_NONFINITE_INITIAL;
        free_workspace(&w);
        return result->status;
    }
    if (o.callback) {
        lbfgsb_iteration info = {0, result->nfev, 0, f, 1.0};
        o.callback(n, x, w.g, &info, o.callback_context);
    }
    for (;;) {
        result->fun = f;
        result->projected_gradient = projected_norm(n, x, w.g, lower, upper);
        if (result->projected_gradient <= o.gtol) {
            result->status = LBFGSB_CONVERGED_GRADIENT; break;
        }
        if (result->nit >= o.maxiter) {
            result->status = LBFGSB_MAX_ITERATIONS; break;
        }
        if (result->nfev >= o.maxfun) {
            result->status = LBFGSB_MAX_EVALUATIONS; break;
        }
        if (!build_hessian(&w) || !cauchy_point(&w, x, lower, upper)) {
            w.count = 0;
            ++result->n_restarts;
            (void)build_hessian(&w);
            if (!cauchy_point(&w, x, lower, upper)) {
                result->status = LBFGSB_LINE_SEARCH_FAILED; break;
            }
        }
        subspace_minimize(&w, x, lower, upper);
        double new_f, accepted_alpha;
        int nls;
        int search = line_search(&w, x, lower, upper, f, objective, context,
                                 &o, result, &new_f, &accepted_alpha, &nls);
        if (search != 1) {
            if (search == 0 && w.count) {
                w.count = 0;
                ++result->n_restarts;
                continue;
            }
            result->status = search < 0 ? LBFGSB_MAX_EVALUATIONS : LBFGSB_LINE_SEARCH_FAILED;
            break;
        }
        /* Save s and y in scratch space, then append only if curvature is
         * sufficiently positive. Skipping leaves the older history intact. */
        for (int i = 0; i < n; ++i) {
            w.step[i] = w.trialx[i] - x[i];
            w.oldg[i] = w.trialg[i] - w.g[i];
        }
        double sy = dot(n, w.step, w.oldg);
        double descent = -dot(n, w.step, w.g);
        double yy = dot(n, w.oldg, w.oldg);
        if (isfinite(sy) && isfinite(yy) && yy > 0.0 &&
            sy > DBL_EPSILON * fmax(descent, 0.0) && sy > DBL_MIN) {
            if (w.count == w.m) {
                size_t bytes = (size_t)(w.m - 1) * n * sizeof(double);
                memmove(w.s, w.s + n, bytes);
                memmove(w.y, w.y + n, bytes);
                --w.count;
            }
            memcpy(w.s + (size_t)w.count * n, w.step, (size_t)n * sizeof(double));
            memcpy(w.y + (size_t)w.count * n, w.oldg, (size_t)n * sizeof(double));
            ++w.count;
            ++result->n_updates;
        } else ++result->n_skipped_updates;
        memcpy(x, w.trialx, (size_t)n * sizeof(double));
        memcpy(w.g, w.trialg, (size_t)n * sizeof(double));
        ++result->nit;
        if (o.callback) {
            lbfgsb_iteration info = {result->nit, result->nfev, nls, new_f, accepted_alpha};
            o.callback(n, x, w.g, &info, o.callback_context);
        }
        double scale = fmax(1.0, fmax(fabs(f), fabs(new_f)));
        int small_reduction = (f - new_f) / scale <= o.ftol;
        f = new_f;
        if (small_reduction) {
            result->fun = f;
            result->projected_gradient = projected_norm(n, x, w.g, lower, upper);
            result->status = result->projected_gradient <= o.gtol ?
                LBFGSB_CONVERGED_GRADIENT : LBFGSB_CONVERGED_FUNCTION;
            break;
        }
    }
    free_workspace(&w);
    return result->status;
}
