#ifndef AGLAIS_C_H
#define AGLAIS_C_H

#include "papillon_generic_c.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
--------------------------------------------------------------------------------------------------------------------------------
AGLAIS: collective and point anomalies against a known baseline (the CAPA model), see aglais_c.c
--------------------------------------------------------------------------------------------------------------------------------
Inputs as for the papillon DP core (a, b, mini, maxi, sup1, sup2, type_cost), plus
  penalty_        penalty of a collective anomaly
  penalty_point_  penalty of a point anomaly; INFINITY disables point anomalies
  mu0_            baseline parameter (mean for the gaussian loss, rate for poisson, ...)
  minl_           minimum length of a collective anomaly (>= 1)
  pruning_        0 = none (OP), 1 = PELT, 2 = papillon
Outputs, for every endpoint t = 0..n:
  bestCost[t]     optimal cost of y_1..y_t
  option[t]       last element of that optimal segmentation: 0 = baseline, 1 = point anomaly at t,
                  2 = collective anomaly ending at t (-1 at t = 0)
  lastTau[t]      that element covers (lastTau[t], t]: for a baseline point, the whole baseline run ending at t
  numberCandidate number of collective-anomaly candidates left at the end
*/
void aglais_generic(const double *a, const double *b, const int *n_, const double *penalty_,
                    const double *penalty_point_, const double *mu0_, const double *mini_, const double *maxi_,
                    const double *sup1_, const double *sup2_, const int *minl_, const int *pruning_,
                    int type_cost, cost_fn cost,
                    int *lastTau, int *option, double *bestCost, int *numberCandidate);

/* .C()/ctypes-safe entry point */
void aglais_dispatch(double *a, double *b, int *n_, double *penalty_, double *penalty_point_, double *mu0_,
                     double *mini_, double *maxi_, double *sup1_, double *sup2_, int *minl_, int *pruning_,
                     int *lastTau, int *option, double *bestCost, int *type_cost, int *numberCandidate);

#ifdef __cplusplus
}
#endif

#endif /* AGLAIS_C_H */
