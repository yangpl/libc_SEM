#ifndef LBFGSB_H
#define LBFGSB_H

#ifdef __cplusplus
extern "C" {
#endif

/* Return f(x) and fill all n entries of grad. Nonfinite trial values cause
 * the line search to shorten its step; the initial evaluation must be finite. */
typedef double (*lbfgsb_objective)(int n, const double *x, double *grad,
                                  void *context);

typedef enum {
    LBFGSB_CONVERGED_GRADIENT = 0,
    LBFGSB_CONVERGED_FUNCTION = 1,
    LBFGSB_MAX_ITERATIONS = 2,
    LBFGSB_MAX_EVALUATIONS = 3,
    LBFGSB_LINE_SEARCH_FAILED = 4,
    LBFGSB_INVALID_ARGUMENT = 5,
    LBFGSB_OUT_OF_MEMORY = 6,
    LBFGSB_NONFINITE_INITIAL = 7
} lbfgsb_status;

typedef struct {
    int nit;                 /* 0 for the initial point, then accepted steps. */
    int nfev;                /* Cumulative function/gradient evaluations. */
    int nls;                 /* Rejected trials in the successful line search. */
    double fun;
    double alpha;            /* Accepted step length; 1 at the initial point. */
} lbfgsb_iteration;

/* Called at the finite initial point and after every accepted step, including
 * the final one. Arrays and info are read-only and valid only during the call. */
typedef void (*lbfgsb_iteration_callback)(int n, const double *x, const double *g,
                                         const lbfgsb_iteration *info, void *context);

typedef struct {
    int maxcor;               /* Number of stored curvature pairs (default 10). */
    double ftol;              /* Relative function reduction (default 2.22e-9). */
    double gtol;              /* Projected gradient infinity norm (default 1e-5). */
    int maxiter;              /* Accepted iterations (default 15000). */
    int maxfun;               /* Joint function/gradient evaluations (15000). */
    int maxls;                /* Trial evaluations per line search (default 20). */
    lbfgsb_iteration_callback callback; /* Optional iteration observer (NULL). */
    void *callback_context;   /* User data for callback (NULL). */
} lbfgsb_options;

typedef struct {
    lbfgsb_status status;
    int nit;
    int nfev;                /* Each callback evaluates both f and grad. */
    int n_updates;
    int n_skipped_updates;
    int n_restarts;
    double fun;
    double projected_gradient;
} lbfgsb_result;

lbfgsb_options lbfgsb_default_options(void);
const char *lbfgsb_status_string(lbfgsb_status status);

/* Minimize with lower[i] <= x[i] <= upper[i]. NULL bound arrays mean
 * unbounded; individual entries may be -INFINITY/+INFINITY. Equal finite
 * bounds fix a variable. A finite starting x is clipped into the box.
 * On return x contains the last accepted point (including on budget/search
 * failure). options may be NULL for defaults; result must be non-NULL.
 * No global mutable state; separate calls can run concurrently. */
lbfgsb_status lbfgsb_minimize(int n, double *x, const double *lower,
                            const double *upper, lbfgsb_objective objective,
                            void *context, const lbfgsb_options *options,
                            lbfgsb_result *result);

#ifdef __cplusplus
}
#endif
#endif
