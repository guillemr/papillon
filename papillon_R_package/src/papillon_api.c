/*
papillon_api.c -- see papillon_api.h. The DP cores (papillon_generic_c.c, aglais_c.c) are called unchanged:
  plain model     op_generic, pelt_generic, papillon_dense_generic_dispatch (papillon with dense arrays and the
                  cost inlined, the version timed in the paper)
  min_seg_len > 1 op_minl, pelt_minl, papillon_minl
  decay < 1       op_decay, pelt_decay, papillon_decay (Gaussian loss only)
  anomalies       aglais_generic
The prior of papillon_run (see papillon_api.h) is passed to the cores as (a_prior, b_prior) = (prior_weight,
prior_weight * prior_mean), with the penalty corrected here; the cores do not change.
*/
#include "papillon_api.h"
#include "papillon_generic_c.h"
#include "aglais_c.h"

#include <math.h>
#include <stdlib.h>

static int valid_loss(int loss) { return loss == 1 || loss == 3 || loss == 4 || loss == 5 || loss == 6; }

static void data_range(const double *y, int n, double *mini, double *maxi) {
  double lo = y[0], hi = y[0];
  for (int i = 1; i < n; i++) {
    if (y[i] < lo) lo = y[i];
    if (y[i] > hi) hi = y[i];
  }
  *mini = lo; *maxi = hi;
}

/* The cores read the data as a (weights) and b = a * y. Without weights, a is a vector of ones and b is y itself.
   *a_mem and *b_mem are what to free afterwards (NULL when nothing was allocated). */
static int make_ab(const double *y, const double *w, int n, const double **a, const double **b,
                   double **a_mem, double **b_mem) {
  *a_mem = NULL; *b_mem = NULL;
  if (w == NULL) {
    double *ones = (double *)malloc((size_t)n * sizeof(double));
    if (ones == NULL) return PAPILLON_ERR_ALLOC;
    for (int i = 0; i < n; i++) ones[i] = 1.0;
    *a_mem = ones; *a = ones; *b = y;
  } else {
    double *wy = (double *)malloc((size_t)n * sizeof(double));
    if (wy == NULL) return PAPILLON_ERR_ALLOC;
    for (int i = 0; i < n; i++) wy[i] = w[i] * y[i];
    *b_mem = wy; *a = w; *b = wy;
  }
  return PAPILLON_OK;
}

/* sum_t w_t y_t^2: added to the Gaussian costs, which the cores compute as sum_t w_t (mu^2 - 2 y_t mu) */
static double weighted_sum_squares(const double *b, const double *y, int n) {
  double s = 0.0;
  for (int i = 0; i < n; i++) s += b[i] * y[i];
  return s;
}

/* estimated parameter of the segment y[start:end): (b + bp) / (a + ap) with (ap, bp) the prior (0 without one),
   with decay the value at its start (the weights of the decay model, decay^(i - start), see papillon_generic_c.c);
   clamped to [mini, maxi] as the costs do, except for the Gaussian cost, which does not clamp */
static double segment_mean(const double *a, const double *b, double ap, double bp, int start, int end, int loss,
                           double decay, double mini, double maxi) {
  double sa = 0.0, sb = 0.0;
  if (decay == 1.0) {
    for (int i = start; i < end; i++) { sa += a[i]; sb += b[i]; }
  } else {
    double g = 1.0;
    for (int i = start; i < end && g > 0.0; i++) {
      sa += a[i] * g * g; sb += b[i] * g;
      g *= decay;
      if (g < 1e-290) g = 0.0;   /* as the cores, which flush the powers of decay to 0 */
    }
  }
  double m = (sb + bp) / (sa + ap);
  if (loss != 1) {
    if (m < mini) m = mini;
    if (m > maxi) m = maxi;
  }
  return m;
}

int papillon_run(const double *y, const double *w, int n, double penalty, int method, int loss, double sup1,
                 int min_seg_len, double decay, double prior_mean, double prior_weight, int keep_candidates,
                 papillon_result *res) {
  res->n_changepoints = 0; res->changepoints = NULL; res->means = NULL; res->candidates = NULL;
  res->cost = NAN; res->n_candidates = 0;
  if (n < 1 || !valid_loss(loss) || method < 0 || method > 2) return PAPILLON_ERR_ARGUMENT;
  if (decay != 1.0 && (loss != 1 || min_seg_len > 1)) return PAPILLON_ERR_ARGUMENT;
  if (min_seg_len > n) return PAPILLON_ERR_ARGUMENT;
  if (!(prior_weight >= 0.0) || !isfinite(prior_weight)) return PAPILLON_ERR_ARGUMENT;
  const int has_prior = prior_weight > 0.0;
  if (has_prior && (!isfinite(prior_mean) || decay != 1.0)) return PAPILLON_ERR_ARGUMENT;
  if (keep_candidates && (method != 2 || min_seg_len > 1 || decay != 1.0)) return PAPILLON_ERR_ARGUMENT;
  if (keep_candidates) {
    res->candidates = (int *)malloc((size_t)n * sizeof(int));
    if (res->candidates == NULL) return PAPILLON_ERR_ALLOC;
  }

  const double *a, *b;
  double *a_mem, *b_mem;
  if (make_ab(y, w, n, &a, &b, &a_mem, &b_mem) != PAPILLON_OK) return PAPILLON_ERR_ALLOC;
  /* zero-initialised, as R's .C() passed them: op_core, pelt_core and papillon_core read bestCost[0] and
     lastTau[0] without setting them */
  int *lastTau = (int *)calloc((size_t)n + 1, sizeof(int));
  double *bestCost = (double *)calloc((size_t)n + 1, sizeof(double));
  if (lastTau == NULL || bestCost == NULL) {
    free(lastTau); free(bestCost); free(a_mem); free(b_mem); free(res->candidates); res->candidates = NULL;
    return PAPILLON_ERR_ALLOC;
  }

  double mini, maxi;
  data_range(y, n, &mini, &maxi);
  const double sup2 = 0.0;
  const cost_fn cost = cost_from_type(loss);
  /* The prior: prior_weight pseudo-observations equal to prior_mean in every segment, i.e. (ap, bp) added to the
     segment sums (a, b) = (sum w, sum w y). It adds Omega(mu) = ap A(mu) - bp mu (in the natural parametrisation of
     the cost) to every segment cost, so the cost of an extra segment, and with it the penalty, would drop by
     min Omega = cost(ap, bp) (min over [mini, maxi], as for the segment costs). Passing pen = penalty - min Omega to
     the cores turns the term into Omega - min Omega >= 0 and keeps the meaning of the penalty. The guard of the
     geometric rule in the cores, pen + min Omega > 0, is then penalty > 0: the rule is always on. Without a prior,
     ap = bp = 0, pen = penalty and the cores run their code without prior. */
  const double ap = has_prior ? prior_weight : 0.0, bp = has_prior ? prior_weight * prior_mean : 0.0;
  const double min_omega = has_prior ? cost(ap, bp, mini, maxi, sup1, sup2) : 0.0;
  const double pen = penalty - min_omega;
  int nc = 0;
  if (decay != 1.0) {   /* no prior here (checked above) */
    if (method == 0) op_decay(a, b, &n, &pen, &decay, lastTau, bestCost, &nc);
    else if (method == 1) pelt_decay(a, b, &n, &pen, &decay, lastTau, bestCost, &nc);
    else papillon_decay(a, b, &n, &pen, &decay, lastTau, bestCost, &nc);
  } else if (min_seg_len > 1) {
    if (method == 0)
      op_minl(a, b, &ap, &bp, &n, &pen, &mini, &maxi, &sup1, &sup2, &min_seg_len, lastTau, bestCost, cost, &nc);
    else if (method == 1)
      pelt_minl(a, b, &ap, &bp, &n, &pen, &mini, &maxi, &sup1, &sup2, &min_seg_len, lastTau, bestCost, cost, &nc);
    else
      papillon_minl(a, b, &ap, &bp, &n, &pen, &mini, &maxi, &sup1, &sup2, &min_seg_len, lastTau, bestCost, cost, &nc);
  } else {
    if (method == 0)
      op_generic(a, b, &ap, &bp, &n, &pen, &mini, &maxi, &sup1, &sup2, lastTau, bestCost, cost, &nc);
    else if (method == 1)
      pelt_generic(a, b, &ap, &bp, &n, &pen, &mini, &maxi, &sup1, &sup2, lastTau, bestCost, cost, &nc);
    else {
      /* the dispatch wrapper takes non-const pointers but does not write to its inputs */
      double ap_ = ap, bp_ = bp, pen_ = pen, lo = mini, hi = maxi, s1 = sup1, s2 = 0.0;
      int nn = n, type = loss;
      if (keep_candidates)   /* the same algorithm, with the per-step counts (a separate entry point) */
        papillon_dense_generic_count_dispatch((double *)a, (double *)b, &ap_, &bp_, &nn, &pen_, &lo, &hi, &s1, &s2,
                                              lastTau, bestCost, &type, &nc, res->candidates);
      else
        papillon_dense_generic_dispatch((double *)a, (double *)b, &ap_, &bp_, &nn, &pen_, &lo, &hi, &s1, &s2,
                                        lastTau, bestCost, &type, &nc);
    }
  }

  int status = PAPILLON_OK;
  int k = 0;
  for (int tau = lastTau[n]; tau > 0; tau = lastTau[tau]) k++;
  if (lastTau[n] < 0 || !isfinite(bestCost[n])) status = PAPILLON_ERR_ARGUMENT;   /* no segmentation found */
  if (status == PAPILLON_OK) {
    res->changepoints = (int *)malloc((size_t)(k > 0 ? k : 1) * sizeof(int));
    res->means = (double *)malloc(((size_t)k + 1) * sizeof(double));
    if (res->changepoints == NULL || res->means == NULL) status = PAPILLON_ERR_ALLOC;
  }
  if (status == PAPILLON_OK) {
    int i = k;
    for (int tau = lastTau[n]; tau > 0; tau = lastTau[tau]) res->changepoints[--i] = tau;
    res->n_changepoints = k;
    for (int j = 0; j <= k; j++) {
      const int start = (j == 0) ? 0 : res->changepoints[j - 1], end = (j == k) ? n : res->changepoints[j];
      res->means[j] = segment_mean(a, b, ap, bp, start, end, loss, decay, mini, maxi);
    }
    /* bestCost counts one penalty pen per segment and Omega in every segment cost; F(n) counts one penalty per
       change and Omega - min Omega per segment: F(n) = bestCost[n] - pen - min Omega = bestCost[n] - penalty */
    res->cost = bestCost[n] - penalty + (loss == 1 ? weighted_sum_squares(b, y, n) : 0.0);
    res->n_candidates = nc;
  } else {
    papillon_result_free(res);
  }
  free(lastTau); free(bestCost); free(a_mem); free(b_mem);
  return status;
}

void papillon_result_free(papillon_result *res) {
  free(res->changepoints); free(res->means); free(res->candidates);
  res->changepoints = NULL; res->means = NULL; res->candidates = NULL; res->n_changepoints = 0;
}

int aglais_run(const double *y, const double *w, int n, double penalty, double penalty_point, double baseline,
               int method, int loss, double sup1, int min_seg_len, aglais_result *res) {
  res->n_collective = 0; res->collective_start = NULL; res->collective_end = NULL; res->collective_means = NULL;
  res->n_point = 0; res->point = NULL; res->cost = NAN; res->n_candidates = 0;
  if (n < 1 || !valid_loss(loss) || method < 0 || method > 2 || min_seg_len < 1) return PAPILLON_ERR_ARGUMENT;

  const double *a, *b;
  double *a_mem, *b_mem;
  if (make_ab(y, w, n, &a, &b, &a_mem, &b_mem) != PAPILLON_OK) return PAPILLON_ERR_ALLOC;
  int *lastTau = (int *)calloc((size_t)n + 1, sizeof(int));
  int *option = (int *)calloc((size_t)n + 1, sizeof(int));
  double *bestCost = (double *)calloc((size_t)n + 1, sizeof(double));
  int *ends = (int *)malloc(((size_t)n + 1) * sizeof(int));
  if (lastTau == NULL || option == NULL || bestCost == NULL || ends == NULL) {
    free(lastTau); free(option); free(bestCost); free(ends); free(a_mem); free(b_mem);
    return PAPILLON_ERR_ALLOC;
  }

  double mini, maxi;
  data_range(y, n, &mini, &maxi);
  const double sup2 = 0.0;
  int nc = 0;
  aglais_generic(a, b, &n, &penalty, &penalty_point, &baseline, &mini, &maxi, &sup1, &sup2, &min_seg_len, &method,
                 loss, cost_from_type(loss), lastTau, option, bestCost, &nc);

  int status = (lastTau[n] < 0 || !isfinite(bestCost[n])) ? PAPILLON_ERR_ARGUMENT : PAPILLON_OK;
  if (status == PAPILLON_OK) {
    /* elements of the optimal segmentation, from the last: each covers (lastTau[t], t], of type option[t] */
    int m = 0;
    for (int t = n; t > 0; t = lastTau[t]) ends[m++] = t;
    int nco = 0, npt = 0;
    for (int j = 0; j < m; j++) {
      if (option[ends[j]] == 2) nco++;
      else if (option[ends[j]] == 1) npt++;
    }
    res->collective_start = (int *)malloc((size_t)(nco > 0 ? nco : 1) * sizeof(int));
    res->collective_end = (int *)malloc((size_t)(nco > 0 ? nco : 1) * sizeof(int));
    res->collective_means = (double *)malloc((size_t)(nco > 0 ? nco : 1) * sizeof(double));
    res->point = (int *)malloc((size_t)(npt > 0 ? npt : 1) * sizeof(int));
    if (res->collective_start == NULL || res->collective_end == NULL || res->collective_means == NULL ||
        res->point == NULL) {
      status = PAPILLON_ERR_ALLOC;
    } else {
      int ic = nco, ip = npt;   /* filled from the end, so that they come out in time order */
      for (int j = 0; j < m; j++) {
        const int t = ends[j];
        if (option[t] == 2) {
          ic--;
          res->collective_start[ic] = lastTau[t];
          res->collective_end[ic] = t;
          res->collective_means[ic] = segment_mean(a, b, 0.0, 0.0, lastTau[t], t, loss, 1.0, mini, maxi);
        } else if (option[t] == 1) {
          res->point[--ip] = t - 1;
        }
      }
      res->n_collective = nco; res->n_point = npt;
      res->cost = bestCost[n] + (loss == 1 ? weighted_sum_squares(b, y, n) : 0.0);
      res->n_candidates = nc;
    }
  }
  if (status != PAPILLON_OK) aglais_result_free(res);
  free(lastTau); free(option); free(bestCost); free(ends); free(a_mem); free(b_mem);
  return status;
}

void aglais_result_free(aglais_result *res) {
  free(res->collective_start); free(res->collective_end); free(res->collective_means); free(res->point);
  res->collective_start = NULL; res->collective_end = NULL; res->collective_means = NULL; res->point = NULL;
  res->n_collective = 0; res->n_point = 0;
}

double papillon_negbin_dispersion(const double *y, int n, int window) {
  double phi = NAN;
  int nn = n, win = window;
  negbin_dispersion_dispatch((double *)y, &nn, &win, &phi);   /* reads y only */
  return phi;
}
