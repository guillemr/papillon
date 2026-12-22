#include "aglais_c.h"
#include <math.h>
#include <stdlib.h>

/*
================================================================================================================================
AGLAIS: exact detection of collective and point anomalies, with papillon pruning
================================================================================================================================
MODEL. The data follow a baseline with known parameter mu0, except in collective anomalies (segments of length >= minl
with their own free parameter) and point anomalies (single points with their own free parameter). This is the CAPA model
of Fisch, Eckley and Fearnhead (2022); for the gaussian loss on standardised data (mu0 = 0, unit variance) the objective
is exactly that of anomaly::capa(type = "mean", max_seg_len = Inf). With F(0) = 0,
  F(t) = min {  F(t-1) + C0(y_t)                                   baseline point
                F(t-1) + C(y_t) + penalty_point                    point anomaly at t
                min_{tau <= t - minl} F(tau) + C(y_{tau+1..t}) + penalty    collective anomaly (tau, t]  }
where C is the minimised segment cost (the papillon cost functions) and C0 the cost at the fixed parameter mu0. Ties are
broken as in CAPA: baseline, then point anomaly, then the collective anomaly with the earliest start.

PRUNING. Only the collective-anomaly candidates tau need pruning; the baseline and point anomaly branches are O(1).
  PELT: tau is removed once F(tau) + C(y_{tau+1..c}) > F(c) for a candidate c that is admissible from the next
        endpoint on (the delayed scheme of pelt_minl in papillon_generic_c.c).
  papillon: tau is removed once its point P_tau = (tau, S_tau) of the cumulative-sum path is no longer a vertex of the
        convex hull of the path (inside it, or on an edge between two other points), as in papillon_generic: tau can
        only start the last collective anomaly of an optimal
        segmentation if no alternative start j does better, and for the exponential-family losses that requires P_tau
        to be a hull vertex of the path over the admissible j. What changes is which j are admissible, i.e. what plays
        the role of papillon's optimal predecessor tau*. It depends on how the optimal segmentation of y_1..y_c ends:
        - a collective anomaly (tau*, c]: as in papillon_minl, j = tau* (the two anomalies merge) and j >= tau* + minl
          (the earlier anomaly keeps length >= minl);
        - a baseline run (t_b, c]: every j in [t_b, c), since shortening the baseline run is always allowed. The
          baseline behaves as a previous segment with fixed parameter mu0; hull vertices are unchanged by the shear
          S_k - k mu0, so mu0 does not enter the test;
        - a point anomaly at c: no admissible j < c (moving the start would absorb the point anomaly), so c gets no
          bounds and is only pruned by the PELT test.
        As in papillon_minl, the pruning of tau is run against the endpoint c of the candidate about to be inserted, so
        that c is admissible whenever tau's removal matters.
There is no maximum segment length: a candidate older than a maximum length would change the admissible j.
*/

/* cost of a segment with sums (a, b) at the fixed parameter mu0 */
static double baseline_cost(int type_cost, cost_fn cost, double a, double b, double mu0, double sup1, double sup2) {
  if (type_cost == 1) return a * mu0 * mu0 - 2.0 * b * mu0;   /* gaussian: a theta^2 - 2 b theta, like cost_gaussian_generic */
  return cost(a, b, mu0, mu0, sup1, sup2);                     /* the other costs clamp their estimate to [mini, maxi] */
}

static int count_list(const int *next) {
  int count = 0, iTau = 0;
  while (next[iTau] >= 0) { count++; iTau = next[iTau] + 1; }
  return count;
}

void aglais_generic(const double *a, const double *b, const int *n_, const double *penalty_,
                    const double *penalty_point_, const double *mu0_, const double *mini_, const double *maxi_,
                    const double *sup1_, const double *sup2_, const int *minl_, const int *pruning_,
                    int type_cost, cost_fn cost,
                    int *lastTau, int *option, double *bestCost, int *numberCandidate) {

  const double penalty = *penalty_, penalty_point = *penalty_point_, mu0 = *mu0_;
  const double mini = *mini_, maxi = *maxi_, sup1 = *sup1_, sup2 = *sup2_;
  const int n = *n_, pruning = *pruning_;
  const int m = (*minl_ < 1) ? 1 : *minl_;
  int s, iTau, tau;

  double *cumA = (double *)malloc((n + 1) * sizeof(double));
  double *cumB = (double *)malloc((n + 1) * sizeof(double));
  cumA[0] = 0.0; cumB[0] = 0.0;
  for (s = 0; s < n; s++) { cumA[s + 1] = cumA[s] + a[s]; cumB[s + 1] = cumB[s] + b[s]; }

  /* candidate list, as in papillon_generic_c.c: next[iTau] is the next live candidate >= iTau, -1 at the end */
  int *next = (int *)malloc((n + 2) * sizeof(int));
  for (s = 0; s < n + 2; s++) next[s] = -1;
  if (m == 1) next[0] = 0;   /* candidate 0 is admissible from endpoint minl on */

  double *boundLow  = (double *)malloc((n + 1) * sizeof(double));
  double *boundHigh = (double *)malloc((n + 1) * sizeof(double));
  bool *boundLowSta  = (bool *)calloc(n + 1, sizeof(bool));
  bool *boundHighSta = (bool *)calloc(n + 1, sizeof(bool));
  boundLow[0] = INFINITY; boundHigh[0] = -INFINITY;   /* no bounds: never pruned by the hull test */

  bestCost[0] = 0.0; lastTau[0] = 0; option[0] = -1;

  for (s = 1; s <= n; s++) {
    const double ya = a[s - 1], yb = b[s - 1];

    /* baseline point, then point anomaly, then collective anomalies (CAPA's tie order) */
    double best = bestCost[s - 1] + baseline_cost(type_cost, cost, ya, yb, mu0, sup1, sup2);
    int opt = 0;
    int lt = (option[s - 1] == 0) ? lastTau[s - 1] : s - 1;   /* start of the baseline run */
    if (penalty_point < INFINITY) {
      const double pc = bestCost[s - 1] + cost(ya, yb, mini, maxi, sup1, sup2) + penalty_point;
      if (pc < best) { best = pc; opt = 1; lt = s - 1; }
    }
    const double cA = cumA[s], cB = cumB[s];
    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      const double c = bestCost[tau] + cost(cA - cumA[tau], cB - cumB[tau], mini, maxi, sup1, sup2) + penalty;
      if (c < best) { best = c; opt = 2; lt = tau; }
      iTau = tau + 1;
    }
    bestCost[s] = best; lastTau[s] = lt; option[s] = opt;

    const int c = s + 1 - m;   /* candidate admissible from endpoint s + 1 on */
    if (c < 0 || (c == 0 && m == 1)) continue;   /* candidate 0 is inserted before the loop when m = 1 */

    double bl = INFINITY, bh = -INFINITY;   /* bounds of c; +INF / -INF = none */
    if (pruning > 0) {
      /* prune against endpoint c: segments (tau, c] and F(c) */
      const double tA = cumA[c], tB = cumB[c], Fc = bestCost[c];
      const int oc = option[c], tauNew = lastTau[c];
      const bool hasBounds = (pruning == 2) && (c > 0) && (oc != 1);
      const int firstMove = (oc == 2) ? tauNew + m : tauNew + 1;   /* smallest admissible j > tauNew */
      if (hasBounds) {
        const double as = tA - cumA[tauNew], bs = tB - cumB[tauNew];
        bl = bh = (as == 0) ? ((bs >= 0) ? INFINITY : -INFINITY) : bs / as;   /* j = tauNew */
      }

      iTau = 0;
      while (next[iTau] >= 0) {
        tau = next[iTau];
        bool lo = boundLowSta[tau], hi = boundHighSta[tau];
        const double as = tA - cumA[tau], bs = tB - cumB[tau];
        if (bestCost[tau] + cost(as, bs, mini, maxi, sup1, sup2) > Fc) { lo = true; hi = true; }   /* PELT */

        double cm = 0.0;
        if (pruning == 2) {
          cm = (as == 0) ? ((bs >= 0) ? INFINITY : -INFINITY) : bs / as;   /* forward mean of (tau, c] */
          lo = lo || (boundLow[tau] <= cm);
          hi = hi || (boundHigh[tau] >= cm);
        }
        boundLowSta[tau] = lo; boundHighSta[tau] = hi;

        if (lo && hi) {
          next[iTau] = next[tau + 1];          /* prune */
        } else {
          if (hasBounds && tau >= firstMove) {  /* admissible j: contributes to the bounds of c */
            if (cm < bl) bl = cm;
            if (cm > bh) bh = cm;
          }
          iTau = tau + 1;
        }
      }
    }
    boundLow[c] = bl; boundHigh[c] = bh;
    next[iTau] = c;   /* iTau is the end of the list, from the pruning pass or from the minimisation */
  }

  *numberCandidate = count_list(next);
  free(cumA); free(cumB); free(next);
  free(boundLow); free(boundHigh); free(boundLowSta); free(boundHighSta);
}

void aglais_dispatch(double *a, double *b, int *n_, double *penalty_, double *penalty_point_, double *mu0_,
                     double *mini_, double *maxi_, double *sup1_, double *sup2_, int *minl_, int *pruning_,
                     int *lastTau, int *option, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  aglais_generic(a, b, n_, penalty_, penalty_point_, mu0_, mini_, maxi_, sup1_, sup2_, minl_, pruning_,
                 type_cost[0], cost, lastTau, option, bestCost, numberCandidate);
}
