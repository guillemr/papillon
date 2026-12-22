/*
papillon_api.h -- the entry points shared by the R and Python packages.

They take the data y (and optional weights w), call the DP cores of papillon_generic_c.c and aglais_c.c, and
return ready-to-use results: changepoints, segment estimates and the optimal penalised cost. The R glue
(papillon_r.c) and the Python extension (_core.c) only convert their arguments and results, so the two
packages run the same code.

Conventions (identical in both languages):
  loss        1 gauss, 3 poisson, 4 bernoulli, 5 gamma (shape in sup1), 6 negbin (dispersion in sup1)
  method      0 op, 1 pelt, 2 papillon
  changepoint tau = number of observations before the change, 1 <= tau <= n - 1, in increasing order
  cost        the minimum of the penalised cost of the paper, F(n) = sum of segment costs + penalty * (number
              of changes), with the Gaussian segment cost sum_t w_t (y_t - mu)^2
  prior       papillon_run only: prior_weight pseudo-observations equal to prior_mean, added to the sufficient
              statistics of every segment (prior_weight = 0: no prior). With Omega the term this adds to a
              segment cost, papillon_run passes penalty - min Omega to the cores, so that the penalty keeps its
              meaning: F(n) = sum of [segment cost + Omega(mu) - min Omega] + penalty * (number of changes), and
              Omega - min Omega >= 0 vanishes at mu = prior_mean (for the losses other than gauss, at prior_mean
              brought into the range of y, as the segment estimates are). For the Gaussian loss it is
              prior_weight (mu - prior_mean)^2. The cores and their PELT and geometric pruning are unchanged.
*/
#ifndef PAPILLON_API_H
#define PAPILLON_API_H

#ifdef __cplusplus
extern "C" {
#endif

#define PAPILLON_OK 0
#define PAPILLON_ERR_ALLOC 1        /* memory allocation failed */
#define PAPILLON_ERR_ARGUMENT 2     /* unknown loss or method, or an invalid combination */

typedef struct {
  int n_changepoints;
  int *changepoints;   /* n_changepoints entries */
  double *means;       /* n_changepoints + 1 entries: the estimated parameter of each segment (with decay: its
                          value at the start of the segment) */
  double cost;         /* F(n) */
  int n_candidates;    /* candidate changepoints still stored at the end of the run */
  int *candidates;     /* NULL, or (keep_candidates) n entries: candidates[t - 1] is the number of candidate
                          changepoints whose cost is computed for F(t), t = 1..n */
} papillon_result;

/* w: NULL for unit weights; decay = 1 for no decay (decay < 1: Gaussian loss and min_seg_len = 1 only).
   prior_weight >= 0, prior_mean: the prior above; prior_weight > 0 is not available with decay < 1, and with
   prior_weight = 0 prior_mean is not read. keep_candidates = 1 also fills res->candidates; papillon pruning on the plain model only (method 2,
   min_seg_len = 1, decay = 1). With keep_candidates = 0 the code that runs is the one without counting. */
int papillon_run(const double *y, const double *w, int n, double penalty, int method, int loss, double sup1,
                 int min_seg_len, double decay, double prior_mean, double prior_weight, int keep_candidates,
                 papillon_result *res);
void papillon_result_free(papillon_result *res);

typedef struct {
  int n_collective;
  int *collective_start;     /* first observation of each collective anomaly, 0-based */
  int *collective_end;       /* one past its last observation, 0-based (the anomaly is y[start:end) ) */
  double *collective_means;  /* estimated parameter of each collective anomaly */
  int n_point;
  int *point;                /* positions of the point anomalies, 0-based */
  double cost;               /* minimum of the penalised cost (for the Gaussian loss, with sum w (y - mu)^2) */
  int n_candidates;
} aglais_result;

int aglais_run(const double *y, const double *w, int n, double penalty, double penalty_point, double baseline,
               int method, int loss, double sup1, int min_seg_len, aglais_result *res);
void aglais_result_free(aglais_result *res);

/* dispersion of the negative binomial loss, estimated as gfpop and dust do (moments on windows) */
double papillon_negbin_dispersion(const double *y, int n, int window);

#ifdef __cplusplus
}
#endif

#endif /* PAPILLON_API_H */
