/*
papillon_generic_c.h -- header of papillon_generic_c.c: the cost functions and the dynamic programming cores
(OP, PELT and papillon).

With a prior (a_prior, b_prior), every PELT pruning test uses the cost of the last segment without the prior,
which keeps PELT exact when the prior acts as a regularisation term (see the note at the top of the .c file).
*/
#ifndef PAPILLON_GENERIC_C_H
#define PAPILLON_GENERIC_C_H

#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
--------------------------------------------------------------------------------------------------------------------------------
COST FUNCTION TYPE
--------------------------------------------------------------------------------------------------------------------------------
A cost function takes (a, b, min, maxi, sup1, sup2) and returns the minimized loss.
sup1 is the shape of the gamma cost and the dispersion of the negative binomial cost;
sup2 is unused -- reserved for future cost functions that need extra fixed parameters.
*/
typedef double (*cost_fn)(double a, double b, double mini, double maxi, double sup1, double sup2);

double cost_gaussian_generic(double a, double b, double mini, double maxi, double sup1, double sup2);
double cost_poisson_continuous_generic(double a, double b, double mini, double maxi, double sup1, double sup2);
double cost_bernoulli_generic(double a, double b, double mini, double maxi, double sup1, double sup2);
double cost_gamma_generic(double a, double b, double mini, double maxi, double sup1, double sup2);
double cost_negbin_generic(double a, double b, double mini, double maxi, double sup1, double sup2);

/* type_cost -> cost function (1 = gaussian, 3 = poisson process, 4 = bernoulli, 5 = gamma,
   6 = negative binomial), NULL if unknown */
cost_fn cost_from_type(int type_cost);

/*
--------------------------------------------------------------------------------------------------------------------------------
DP CORE FUNCTIONS -- no constraint on segment length
--------------------------------------------------------------------------------------------------------------------------------
numberCandidate (output): number of candidates still active once the run completes.
*/
void op_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                 const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                 const double *sup1_, const double *sup2_,
                 int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);

void pelt_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                   const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                   const double *sup1_, const double *sup2_,
                   int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);

void papillon_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                        const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                        const double *sup1_, const double *sup2_,
                        int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);

/*
--------------------------------------------------------------------------------------------------------------------------------
DP CORE FUNCTIONS -- every segment has length >= min_l
--------------------------------------------------------------------------------------------------------------------------------
Same interface as above plus minl_ (min_l >= 1). With min_l = 1 they return the same
segmentation as their unconstrained counterparts. Endpoints t < min_l admit no valid
segmentation: bestCost[t] = INFINITY and lastTau[t] = -1 there (and at n if n < min_l).
*/
void op_minl(const double *a, const double *b, const double *a_prior, const double *b_prior,
             const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
             const double *sup1_, const double *sup2_, const int *minl_,
             int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);

void pelt_minl(const double *a, const double *b, const double *a_prior, const double *b_prior,
               const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
               const double *sup1_, const double *sup2_, const int *minl_,
               int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);

void papillon_minl(const double *a, const double *b, const double *a_prior, const double *b_prior,
                   const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                   const double *sup1_, const double *sup2_, const int *minl_,
                   int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);

/*
--------------------------------------------------------------------------------------------------------------------------------
DP CORE FUNCTIONS -- gaussian cost with exponential decay of the mean within segments
--------------------------------------------------------------------------------------------------------------------------------
mu_s = decay * mu_{s-1} inside a segment, 0 < decay <= 1 (gfpop's null edge with decay; the unconstrained AR(1) spike
model of Jewell et al., 2020). a = weights, b = a * y. decay = 1 gives op_generic / pelt_generic / papillon_generic with
the gaussian cost.
*/
void op_decay(const double *a, const double *b, const int *n_, const double *penalty_, const double *decay_,
              int *lastTau, double *bestCost, int *numberCandidate);

void pelt_decay(const double *a, const double *b, const int *n_, const double *penalty_, const double *decay_,
                int *lastTau, double *bestCost, int *numberCandidate);

void papillon_decay(const double *a, const double *b, const int *n_, const double *penalty_, const double *decay_,
                    int *lastTau, double *bestCost, int *numberCandidate);

/*
--------------------------------------------------------------------------------------------------------------------------------
DISPATCH WRAPPERS (type_cost: 1 = gaussian, 3 = poisson process, 4 = bernoulli,
5 = gamma with known shape sup1 -- sup1 <= 0 means shape 1, i.e. exponential --, 6 = negative binomial
with known dispersion sup1 -- sup1 <= 0 means dispersion 1, i.e. geometric), safe to call from R's .C()
--------------------------------------------------------------------------------------------------------------------------------
*/
void op_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                          double *penalty_, double *mini_, double *maxi_,
                          double *sup1_, double *sup2_,
                          int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void pelt_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                            double *penalty_, double *mini_, double *maxi_,
                            double *sup1_, double *sup2_,
                            int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void papillon_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                                 double *penalty_, double *mini_, double *maxi_,
                                 double *sup1_, double *sup2_,
                                 int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void op_minl_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                      double *penalty_, double *mini_, double *maxi_,
                      double *sup1_, double *sup2_, int *minl_,
                      int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void pelt_minl_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                        double *penalty_, double *mini_, double *maxi_,
                        double *sup1_, double *sup2_, int *minl_,
                        int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void papillon_minl_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                            double *penalty_, double *mini_, double *maxi_,
                            double *sup1_, double *sup2_, int *minl_,
                            int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void op_decay_dispatch(double *a, double *b, int *n_, double *penalty_, double *decay_,
                       int *lastTau, double *bestCost, int *numberCandidate);

void pelt_decay_dispatch(double *a, double *b, int *n_, double *penalty_, double *decay_,
                         int *lastTau, double *bestCost, int *numberCandidate);

void papillon_decay_dispatch(double *a, double *b, int *n_, double *penalty_, double *decay_,
                             int *lastTau, double *bestCost, int *numberCandidate);

/* changepoints from lastTau (length n + 1), in increasing order, into out[0..*k_ - 1] */
void backtrack_dispatch(int *lastTau, int *n_, int *out, int *k_);

/* dispersion of the negative binomial cost as gfpop and dust estimate it (moments on windows of *window_ points) */
void negbin_dispersion_dispatch(double *y, int *n_, int *window_, double *phi_);

/*
--------------------------------------------------------------------------------------------------------------------------------
  PAPILLON, DENSE ARRAYS -- same results as papillon_generic (bit for bit), faster
--------------------------------------------------------------------------------------------------------------------------------
  Plain model only (no decay). The live candidates are stored in dense arrays instead of a linked list; see
  papillon_generic_c.c. The dispatch wrapper takes the same arguments as papillon_generic_dispatch.
*/
void papillon_dense_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                            const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                            const double *sup1_, const double *sup2_,
                            int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate);
  
void papillon_dense_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                                       double *penalty_, double *mini_, double *maxi_,
                                       double *sup1_, double *sup2_,
                                       int *lastTau, double *bestCost, int *type_cost, int *numberCandidate);

void papillon_dense_generic_count_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                                           double *penalty_, double *mini_, double *maxi_,
                                           double *sup1_, double *sup2_,
                                           int *lastTau, double *bestCost, int *type_cost, int *numberCandidate,
                                           int *nbCand);
#ifdef __cplusplus
}
#endif

#endif /* PAPILLON_GENERIC_C_H */
