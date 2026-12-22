#include "papillon_generic_c.h"
#include <math.h>
#include <stdlib.h>

/*
================================================================================================================================
papillon_generic_c.c -- the dynamic programming cores (OP, PELT and papillon) and the cost functions
================================================================================================================================
The functions are declared and described in papillon_generic_c.h. The notes below explain how the pruning rules are kept
exact when a prior (a_prior, b_prior) is given.

PRIOR AND PELT. The prior adds (a_prior, b_prior) to the sufficient statistics of every segment. This is a regularisation
term Omega per segment, and with it C(tau, t) + C(t, T) <= C(tau, T) may fail: splitting a segment adds one more prior
term. The PELT test "F(tau) + C(tau, t) > F(t)" is then no longer valid. It is valid again if the cost of the segment
(tau, t] in the test is computed WITHOUT the prior (Appendix "PELT pruning with a regularisation term" of the paper):
for any T > t, with mu the optimal parameter of (tau, T],
    C(tau, T) = sum_{(tau, t]} gamma(mu) + [ sum_{(t, T]} gamma(mu) + Omega(mu) ] >= Ctilde(tau, t) + C(t, T),
so F(tau) + Ctilde(tau, t) > F(t) implies that t beats tau at every later endpoint. Ctilde keeps the box [mini, maxi]
(mu is in the box, so the inequality still holds) and drops only the prior. Every PELT test below (pelt_core,
papillon_core, pelt_minl, papillon_minl, papillon_dense_core) uses Ctilde; the minimisation itself, i.e. F, still uses
the cost with the prior. The geometric (papillon) test is unchanged: it only compares segment means, and Omega cancels
in Lemma 1.

PRIOR AND GEOMETRIC PRUNING. The geometric rule (Theorem 1 of the paper) needs the effective penalty beta + min Omega
to be positive: in the edge case of Lemma 1 the alternative "no change" segmentation only wins by beta + min Omega.
With the pseudo-count prior, Omega(theta) = a_prior A(theta) - b_prior theta, so min Omega = cost(a_prior, b_prior, ...),
the cost function itself. If penalty + cost(a_prior, b_prior, ...) <= 0 (adding a change then lowers the cost), the
papillon cores switch the geometric rule off and keep only the PELT test, which is valid whatever the sign of Omega.
Random tests (Gaussian and Poisson, priors of both signs) found wrong segmentations in papillon_minl only in that case;
with the guard, all variants match OP.

PRIOR FLAG. As for decay, pelt_core, papillon_core and papillon_dense_core take a constant `prior` flag and the
wrappers call them with 0 when a_prior = b_prior = 0 and with 1 otherwise, so each inlined copy has no prior test in
its inner loops.

COST OF THE PRIOR. With a_prior = b_prior = 0, Ctilde = C: the cores reuse the value already computed for the
minimisation (no extra cost evaluation), and the geometric rule is always on.
With a prior, each PELT test costs one extra evaluation of the cost function
per candidate.
*/

/*
--------------------------------------------------------------------------------------------------------------------------------
COST FUNCTION MINIMIZATION
--------------------------------------------------------------------------------------------------------------------------------
*/

/* L2-cost: a theta^2 - 2 b theta, optimal in theta = b/a, minimum = -b^2/a */
double cost_gaussian_generic(double a, double b, double mini, double maxi, double sup1, double sup2) {
  (void)mini; (void)maxi; (void)sup1; (void)sup2;
  return -b * b / a;
}

/* Poisson-process cost: a theta - b log(theta), theta clamped to [mini, maxi].
   0 log(0) = 0: a segment summing to 0 with mini = 0 costs 0 (not NaN). */
double cost_poisson_continuous_generic(double a, double b, double mini, double maxi, double sup1, double sup2) {
  (void)sup1; (void)sup2;
  double mean_est;
  if (a == 0) {
    mean_est = maxi;
  } else {
    mean_est = b / a;
    if (mean_est < mini) mean_est = mini;
    if (mean_est > maxi) mean_est = maxi;
  }
  return mean_est * a - (b == 0 ? 0.0 : b * log(mean_est));
}

/* Bernoulli cost: -b log(theta) - (a - b) log(1 - theta), theta clamped to [mini, maxi], with 0 <= mini <= maxi <= 1.
   With a_i = 1 and b_i = y_i in {0, 1}, optimal in theta = b/a, the proportion of ones.
   0 log(0) = 0: a segment of only zeros or only ones costs 0. */
double cost_bernoulli_generic(double a, double b, double mini, double maxi, double sup1, double sup2) {
  (void)sup1; (void)sup2;
  double mean_est;
  if (a == 0) {
    mean_est = maxi;
  } else {
    mean_est = b / a;
    if (mean_est < mini) mean_est = mini;
    if (mean_est > maxi) mean_est = maxi;
  }
  double c = 0.0;
  if (b != 0) c -= b * log(mean_est);
  if (a != b) c -= (a - b) * log1p(-mean_est);
  return c;
}

/* Gamma cost, change in scale with known shape k = sup1: k (b/theta + a log(theta)), theta the mean
   (shape * scale), clamped to [mini, maxi]. With a_i = 1 and b_i = y_i > 0, optimal in theta = b/a,
   minimum = k a (1 + log(b/a)). k only rescales the cost, i.e. divides the penalty by k.
   sup1 <= 0 is read as k = 1: the exponential distribution. A change in variance of centred Gaussian
   data is b_i = y_i^2 with k = 1/2. */
double cost_gamma_generic(double a, double b, double mini, double maxi, double sup1, double sup2) {
  (void)sup2;
  const double shape = (sup1 > 0) ? sup1 : 1.0;
  double mean_est;
  if (a == 0) {
    mean_est = maxi;
  } else {
    mean_est = b / a;
    if (mean_est < mini) mean_est = mini;
    if (mean_est > maxi) mean_est = maxi;
  }
  return shape * (b / mean_est + a * log(mean_est));
}

/* Negative binomial cost, change in mean with known dispersion (size) phi = sup1:
   phi a log(1 + theta/phi) + b log(1 + phi/theta), theta the mean, clamped to [mini, maxi].
   With a_i = 1 and b_i = y_i in {0, 1, 2, ...}, this is the negative log-likelihood of NB(size phi, mean theta) up to
   terms in y_i only, chosen so that a segment of zeros costs 0; optimal in theta = b/a. Per point it is
   (y + phi) log(theta + phi) - y log(theta) - phi log(phi). sup1 <= 0 is read as phi = 1 (the geometric distribution).
   gfpop and dust (type / model "negbin") minimise this cost with phi = 1 on the data y / phi: the cost of (a, b) here
   is phi times theirs on (a, b / phi), so (b = y, sup1 = phi, penalty) gives their segmentation of y / phi with
   penalty / phi. Their estimate of phi is negbin_dispersion_dispatch below. As phi -> infinity this tends to the
   Poisson cost (plus b log(phi), the same for every segmentation). */
double cost_negbin_generic(double a, double b, double mini, double maxi, double sup1, double sup2) {
  (void)sup2;
  const double phi = (sup1 > 0) ? sup1 : 1.0;
  double mean_est;
  if (a == 0) {
    mean_est = maxi;
  } else {
    mean_est = b / a;
    if (mean_est < mini) mean_est = mini;
    if (mean_est > maxi) mean_est = maxi;
  }
  return phi * a * log1p(mean_est / phi) + (b == 0 ? 0.0 : b * log1p(phi / mean_est));
}

/* type_cost -> cost function: 1 = gaussian, 3 = poisson process, 4 = bernoulli, 5 = gamma (shape in
   sup1), 6 = negative binomial (dispersion in sup1). NULL for an unknown type, in which case the dispatch
   wrappers do nothing. */
cost_fn cost_from_type(int type_cost) {
  switch (type_cost) {
    case 1: return cost_gaussian_generic;
    case 3: return cost_poisson_continuous_generic;
    case 4: return cost_bernoulli_generic;
    case 5: return cost_gamma_generic;
    case 6: return cost_negbin_generic;
    default: return NULL;
  }
}

/*
--------------------------------------------------------------------------------------------------------------------------------
SEGMENT STATISTICS
--------------------------------------------------------------------------------------------------------------------------------
op / pelt / papillon only see the data through the sums (A, B) of a segment (tau, t], given to the cost function, and,
for papillon, through segment means B / A. They are computed in one of two ways.

PREFIX SUMS (gamma = 1, the plain model). cumA[k] / cumB[k] is the sum of a[0..k-1] / b[0..k-1]. The sum over any
segment (tau, i] is then a single subtraction: cumA[i] - cumA[tau]. This replaces the aSum[tau]/bSum[tau] arrays that
op/pelt/papillon used to maintain by mutating one entry per live candidate per step -- those arrays, and the stores that
kept them up to date, are gone; only cumA/cumB are computed, once, up front.

This trades exactness for speed: floating-point subtraction of two large sums is less accurate than the original's
incremental accumulation, particularly if the signal sits far from zero. Centering/scaling the input so this doesn't
matter is left to the caller (the R wrapper).

EXPONENTIAL DECAY (0 < gamma < 1, gaussian cost). Within a segment the mean decays geometrically, mu_s = gamma mu_{s-1},
as on gfpop's null edges with decay, and as the calcium in the AR(1) spike model of Jewell et al. (2020, Biostatistics),
without its positivity constraint. Writing mu_s = c gamma^s, the loss of a segment, sum_s a_s (y_s - c gamma^s)^2 with
b_s = a_s y_s, is a weighted gaussian loss in the single parameter c, with weights a_s gamma^(2s) and sums b_s gamma^s.
So op / pelt / papillon apply unchanged; papillon compares values of c, i.e. means in these weights.
gamma^s underflows on long signals, so these weights are never formed. A segment (tau, t], L = t - tau, is parametrised
by its start value c_{tau+1}, with weights gamma^(s - tau - 1) <= 1, computed from backward filters:
    A = sum a_s gamma^(2(s-tau-1)) = EA[tau] - gamma^(2L) EA[t],    EA[k] = a_{k+1} + gamma^2 EA[k+1],  EA[n] = 0
    B = sum b_s gamma^(s-tau-1)    = EB[tau] - gamma^L EB[t],       EB[k] = b_{k+1} + gamma EB[k+1],    EB[n] = 0
and its minimised loss is -B^2/A. (The end value would need the weights gamma^(s - t) >= 1, which overflow.) Papillon
compares, for a candidate tau, the means of segments ending at tau (its bounds) with the means of segments starting at
tau + 1 (the forward means); both are put on the scale of c gamma^tau, the value of the mean at time tau:
    segment (i, tau] ending at tau:       its end value,          (B / A) gamma^(tau - i - 1)    -> seg_end_mean
    segment (tau, t] starting at tau + 1: its start value / gamma, (B / A) / gamma               -> seg_forward_mean
With gamma = 1 both are the plain mean B / A.
*/
static void prefix_sums(const double *x, int n, double *cum) {
  cum[0] = 0.0;
  for (int i = 0; i < n; i++) cum[i + 1] = cum[i] + x[i];
}

/* The three cores below are written once and inlined into each public wrapper with a constant `decay` flag, so each
   wrapper gets a copy without the mode test in its inner loops (and, for the decay wrappers, with the gaussian cost
   called directly rather than through a pointer). Without the forced inlining this costs 5-40% of the run time. */
#if defined(__GNUC__)
#define CORE_INLINE static inline __attribute__((always_inline))
#else
#define CORE_INLINE static inline
#endif

typedef struct {
  double gamma;
  double *cumA, *cumB;         /* no decay: prefix sums, indices 0..n */
  double *EA, *EB, *g1, *g2;   /* decay: backward filters (indices 0..n), g1[L] = gamma^L and g2[L] = gamma^(2L)
                                  (L = 0..n), flushed to 0 before they turn subnormal */
} seg_stats;

/* returned by value, so that the cores keep its fields in registers (its address never escapes) */
static seg_stats seg_stats_make(const double *a, const double *b, int n, double gamma, int decay) {
  int k;
  seg_stats s;
  s.gamma = gamma;
  s.cumA = s.cumB = s.EA = s.EB = s.g1 = s.g2 = NULL;
  if (!decay) {
    s.cumA = (double *)malloc((n + 1) * sizeof(double));
    s.cumB = (double *)malloc((n + 1) * sizeof(double));
    prefix_sums(a, n, s.cumA);
    prefix_sums(b, n, s.cumB);
    return s;
  }
  s.EA = (double *)malloc((n + 1) * sizeof(double));
  s.EB = (double *)malloc((n + 1) * sizeof(double));
  s.g1 = (double *)malloc((n + 1) * sizeof(double));
  s.g2 = (double *)malloc((n + 1) * sizeof(double));
  const double g2 = gamma * gamma;
  s.EA[n] = 0.0; s.EB[n] = 0.0;
  for (k = n - 1; k >= 0; k--) {
    s.EA[k] = a[k] + g2 * s.EA[k + 1];
    s.EB[k] = b[k] + gamma * s.EB[k + 1];
  }
  s.g1[0] = 1.0; s.g2[0] = 1.0;
  for (k = 1; k <= n; k++) {
    s.g1[k] = s.g1[k - 1] * gamma; if (s.g1[k] < 1e-290) s.g1[k] = 0.0;
    s.g2[k] = s.g2[k - 1] * g2;    if (s.g2[k] < 1e-290) s.g2[k] = 0.0;
  }
  return s;
}

static void seg_stats_free(seg_stats s) {
  free(s.cumA); free(s.cumB); free(s.EA); free(s.EB); free(s.g1); free(s.g2);
}

/* The endpoint t enters the sums of every segment (tau, t] through one value per sum, eA and eB, which the cores
   load once per step (cumA[t], cumB[t] or EA[t], EB[t]) */
CORE_INLINE double seg_endA(const seg_stats *s, int t, const int decay) { return decay ? s->EA[t] : s->cumA[t]; }
CORE_INLINE double seg_endB(const seg_stats *s, int t, const int decay) { return decay ? s->EB[t] : s->cumB[t]; }

/* sums of the segment (tau, t] */
CORE_INLINE double seg_A(const seg_stats *s, int tau, int t, double eA, const int decay) {
  return decay ? s->EA[tau] - s->g2[t - tau] * eA : eA - s->cumA[tau];
}
CORE_INLINE double seg_B(const seg_stats *s, int tau, int t, double eB, const int decay) {
  return decay ? s->EB[tau] - s->g1[t - tau] * eB : eB - s->cumB[tau];
}

/* b / a, and +/-INF for an empty segment (a = 0) */
static inline double ratio(double b, double a) {
  if (a == 0) return (b >= 0) ? INFINITY : -INFINITY;
  return b / a;
}

/* mean of the segment (tau, t] on the scale of time tau: compared with the bounds of candidate tau */
CORE_INLINE double seg_forward_mean(const seg_stats *s, int tau, int t, double eA, double eB, const int decay) {
  if (!decay) return ratio(seg_B(s, tau, t, eB, 0), seg_A(s, tau, t, eA, 0));
  return seg_B(s, tau, t, eB, 1) / (s->gamma * seg_A(s, tau, t, eA, 1));   /* A > 0 under decay: a segment has a point */
}

/* mean of the segment (tau, t] on the scale of time t: a bound of the new candidate t */
CORE_INLINE double seg_end_mean(const seg_stats *s, int tau, int t, double eA, double eB, const int decay) {
  if (!decay) return ratio(seg_B(s, tau, t, eB, 0), seg_A(s, tau, t, eA, 0));
  return seg_B(s, tau, t, eB, 1) / seg_A(s, tau, t, eA, 1) * s->g1[t - tau - 1];
}

/*
--------------------------------------------------------------------------------------------------------------------------------
CANDIDATE LIST -- SIZE AND SENTINEL
--------------------------------------------------------------------------------------------------------------------------------
next[] encodes the live-candidate list: starting from iTau = 0, next[iTau] is the
next live candidate at or after position iTau, or -1 once the list is exhausted.
Candidates take values in 0..n, and the main loop only ever dereferences next[tau+1]
for a tau it just read from the list -- since it never processes the candidate it
creates in its own final iteration, tau+1 never exceeds n there.

A trailing traversal added *after* the main loop (to count survivors, or for any
future diagnostic) is different: it always reaches the final candidate, tau = n,
and then looks up next[n+1]. So next[] is allocated with one extra guard slot,
size n+2, initialized to -1 like every other entry -- next[n+1] is a real, defined
array element rather than a one-past-the-end read, and every traversal terminates
correctly with no special-cased bound check.
*/
static int count_candidates(const int *next) {
  int count = 0, iTau = 0;
  while (next[iTau] >= 0) { count++; iTau = next[iTau] + 1; }
  return count;
}

/*
--------------------------------------------------------------------------------------------------------------------------------
OP FUNCTION
--------------------------------------------------------------------------------------------------------------------------------
One core, op_core, for the plain model (op_generic: gamma = 1, any cost) and the decay model (op_decay: gaussian cost).
*/
CORE_INLINE void op_core(const double *a, const double *b, double ap, double bp, int n, double penalty,
                         double mini, double maxi, double sup1, double sup2, double gamma, const int decay,
                         cost_fn cost, int *lastTau, double *bestCost, int *numberCandidate) {
  int i, iTau, tau;
  const seg_stats s = seg_stats_make(a, b, n, gamma, decay);

  int *next = (int *)malloc((n + 2) * sizeof(int));   /* +1 guard slot, see note above */
  for (i = 0; i < n + 2; i++) next[i] = -1;
  next[0] = 0;

  for (i = 0; i < n; i++) {
    const int t = i + 1;
    const double eA = seg_endA(&s, t, decay), eB = seg_endB(&s, t, decay);   /* loop-invariant per step */
    double best = INFINITY;
    int lt = -1;

    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      const double as = seg_A(&s, tau, t, eA, decay) + ap;
      const double bs = seg_B(&s, tau, t, eB, decay) + bp;
      const double c = bestCost[tau] + cost(as, bs, mini, maxi, sup1, sup2);
      if (c < best) { best = c; lt = tau; }
      iTau = tau + 1;
    }
    bestCost[t] = best + penalty;
    lastTau[t] = lt;
    next[iTau] = t;
  }

  /* Count survivors in the final candidate list (op never prunes, so this is
     always n+1 -- included anyway, for a uniform interface across the three
     algorithms and as a sanity check). */
  *numberCandidate = count_candidates(next);
  seg_stats_free(s); free(next);
}

void op_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                 const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                 const double *sup1_, const double *sup2_,
                 int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {
  op_core(a, b, a_prior[0], b_prior[0], *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1.0, 0, cost,
          lastTau, bestCost, numberCandidate);
}

void op_decay(const double *a, const double *b, const int *n_, const double *penalty_, const double *decay_,
              int *lastTau, double *bestCost, int *numberCandidate) {
  if (*decay_ == 1.0)   /* no decay: the plain gaussian copy, same results as op_generic */
    op_core(a, b, 0.0, 0.0, *n_, *penalty_, 0.0, 0.0, 0.0, 0.0, 1.0, 0, cost_gaussian_generic,
            lastTau, bestCost, numberCandidate);
  else
    op_core(a, b, 0.0, 0.0, *n_, *penalty_, 0.0, 0.0, 0.0, 0.0, *decay_, 1, cost_gaussian_generic,
            lastTau, bestCost, numberCandidate);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
PELT FUNCTION
--------------------------------------------------------------------------------------------------------------------------------
Same structure as op_core, plus PELT's own pruning check,
deferred by one step so it can be folded into the update pass instead of run as
a separate traversal: PELT's condition is "this candidate can never be optimal
again", so testing it against bestCost[i] (available at the start of step i+1)
rather than bestCost[i+1] (which doesn't exist yet) only removes a candidate one
step later than the original -- the set of survivors at the end is unchanged.
*/
CORE_INLINE void pelt_core(const double *a, const double *b, double ap, double bp, int n, double penalty,
                           double mini, double maxi, double sup1, double sup2, double gamma, const int decay,
                           const int prior, cost_fn cost, int *lastTau, double *bestCost, int *numberCandidate) {
  int i, iTau, tau;
  const seg_stats s = seg_stats_make(a, b, n, gamma, decay);

  int *next = (int *)malloc((n + 2) * sizeof(int));   /* +1 guard slot, see note above */
  for (i = 0; i < n + 2; i++) next[i] = -1;
  next[0] = 0;

  double *iCost = (double *)malloc((n + 1) * sizeof(double));
  for (i = 0; i < n + 1; i++) iCost[i] = -INFINITY;  /* a fresh candidate is never pre-pruned */

  double prevBest = INFINITY;   /* bestCost[i], known at the start of step i+1 */
  const bool has_prior = prior;   /* compile-time constant in each inlined copy (see PRIOR FLAG) */

  for (i = 0; i < n; i++) {
    const int t = i + 1;
    const double eA = seg_endA(&s, t, decay), eB = seg_endB(&s, t, decay);   /* loop-invariant per step */
    double best = INFINITY;
    int lt = -1;

    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      if (iCost[tau] > prevBest) {       /* PELT pruning test, deferred by one step */
        next[iTau] = next[tau + 1];
        continue;
      }
      const double as = seg_A(&s, tau, t, eA, decay);   /* raw segment sums -- prior added at cost time only */
      const double bs = seg_B(&s, tau, t, eB, decay);
      const double c = bestCost[tau] + cost(as + ap, bs + bp, mini, maxi, sup1, sup2);
      /* PELT test value: cost of (tau, t] without the prior (see the note at the top of the file) */
      iCost[tau] = has_prior ? bestCost[tau] + cost(as, bs, mini, maxi, sup1, sup2) : c;
      if (c < best) { best = c; lt = tau; }
      iTau = tau + 1;
    }
    best += penalty;
    bestCost[t] = best;
    lastTau[t] = lt;
    prevBest = best;
    next[iTau] = t;
  }

  *numberCandidate = count_candidates(next);
  seg_stats_free(s); free(next); free(iCost);
}

void pelt_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                   const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                   const double *sup1_, const double *sup2_,
                   int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {
  if (a_prior[0] == 0.0 && b_prior[0] == 0.0)   /* no prior: the copy without the extra PELT cost evaluation */
    pelt_core(a, b, 0.0, 0.0, *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1.0, 0, 0, cost,
              lastTau, bestCost, numberCandidate);
  else
    pelt_core(a, b, a_prior[0], b_prior[0], *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1.0, 0, 1, cost,
              lastTau, bestCost, numberCandidate);
}

void pelt_decay(const double *a, const double *b, const int *n_, const double *penalty_, const double *decay_,
                int *lastTau, double *bestCost, int *numberCandidate) {
  if (*decay_ == 1.0)   /* no decay: the plain gaussian copy, same results as pelt_generic */
    pelt_core(a, b, 0.0, 0.0, *n_, *penalty_, 0.0, 0.0, 0.0, 0.0, 1.0, 0, 0, cost_gaussian_generic,
              lastTau, bestCost, numberCandidate);
  else
    pelt_core(a, b, 0.0, 0.0, *n_, *penalty_, 0.0, 0.0, 0.0, 0.0, *decay_, 1, 0, cost_gaussian_generic,
              lastTau, bestCost, numberCandidate);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
PAPILLON FUNCTION
--------------------------------------------------------------------------------------------------------------------------------
boundLow/boundHigh/boundLowSta/boundHighSta stay as arrays: they are genuine DP state
carried across steps (the running envelope of segment means, and whether each
candidate has been geometrically ruled out), not something derivable from a, b
alone, so prefix sums don't apply to them.

The original made five traversals of the candidate list per data point:
  (1) update & minimize  (2) PELT status  (3) geometry  (4) removal  (5) bounds for i+1
(2)-(5) all depend only on bestCost[i+1] and tauNew, both known after (1), and each
candidate's outcome depends only on its own data -- so they fuse into one pass.

A candidate's bounds are means of segments ending at it, its forward means those of
segments starting after it (see SEGMENT STATISTICS for their scale under decay); with
gamma = 1 they are the same number, computed once.
 
Note/TODO: this function could be made faster (10-20%) by densifying the array 
 of candidate changepoint. The idea is to have the current candidate always at the beginning of the
 cand, cA_, cB_, F_... vectors and allow for a for loop rather than a while.
 see line 72 and 73 of note_papillon.c
 It is not completely trivial or usefull to extend this to all other algorithm. 
*/
CORE_INLINE void papillon_core(const double *a, const double *b, double ap, double bp, int n, double penalty,
                               double mini, double maxi, double sup1, double sup2, double gamma, const int decay,
                               const int prior, cost_fn cost, int *lastTau, double *bestCost, int *numberCandidate) {
  int i, iTau, tau;
  const seg_stats s = seg_stats_make(a, b, n, gamma, decay);

  int *next = (int *)malloc((n + 2) * sizeof(int));   /* +1 guard slot, see note above */
  for (i = 0; i < n + 2; i++) next[i] = -1;
  next[0] = 0;

  double *iCost = (double *)malloc((n + 1) * sizeof(double));
  double *boundLow  = (double *)calloc(n + 1, sizeof(double));
  double *boundHigh = (double *)calloc(n + 1, sizeof(double));
  bool *boundLowSta  = (bool *)calloc(n + 1, sizeof(bool));
  bool *boundHighSta = (bool *)calloc(n + 1, sizeof(bool));
  const bool has_prior = prior;   /* compile-time constant in each inlined copy (see PRIOR FLAG) */
  /* geometric rule only if the effective penalty penalty + min Omega is positive (see the note at the top) */
  const bool geom = !has_prior || penalty + cost(ap, bp, mini, maxi, sup1, sup2) > 0;

  for (i = 0; i < n; i++) {
    const int t = i + 1;
    const double eA = seg_endA(&s, t, decay), eB = seg_endB(&s, t, decay);   /* loop-invariant per step */
    double best = INFINITY;
    int lt = -1;

    /* PASS 1: update & minimize */
    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      const double as = seg_A(&s, tau, t, eA, decay);   /* raw segment sum -- prior added at cost time only */
      const double bs = seg_B(&s, tau, t, eB, decay);
      const double c = bestCost[tau] + cost(as + ap, bs + bp, mini, maxi, sup1, sup2);
      /* PELT test value: cost of (tau, t] without the prior (see the note at the top of the file) */
      iCost[tau] = has_prior ? bestCost[tau] + cost(as, bs, mini, maxi, sup1, sup2) : c;
      if (c < best) { best = c; lt = tau; }
      iTau = tau + 1;
    }
    best += penalty;
    bestCost[t] = best;
    lastTau[t] = lt;

    const int tauNew = lt;
    double bl = seg_end_mean(&s, tauNew, t, eA, eB, decay), bh = bl;

    /* PASS 2: PELT status + geometry + removal + bounds for t, all fused */
    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      bool lo = boundLowSta[tau], hi = boundHighSta[tau];
      if (iCost[tau] > best) { lo = true; hi = true; }

      double fm = 0.0;
      if (tau != 0) {   /* tau 0 has no meaningful bounds, excluded as before */
        fm = seg_forward_mean(&s, tau, t, eA, eB, decay);
        if (geom) {
          lo = lo || (boundLow[tau] <= fm);
          hi = hi || (boundHigh[tau] >= fm);
        }
      }
      boundLowSta[tau] = lo; boundHighSta[tau] = hi;

      if (lo && hi) {
        next[iTau] = next[tau + 1];          /* prune */
      } else {
        if (tau > tauNew) {                  /* survivor contributes to new bounds */
          const double em = decay ? seg_end_mean(&s, tau, t, eA, eB, 1) : fm;
          if (em < bl) bl = em;
          if (em > bh) bh = em;
        }
        iTau = tau + 1;
      }
    }

    boundLow[t] = bl;
    boundHigh[t] = bh;
    next[iTau] = t;
  }

  *numberCandidate = count_candidates(next);
  seg_stats_free(s); free(next); free(iCost);
  free(boundLow); free(boundHigh); free(boundLowSta); free(boundHighSta);
}

void papillon_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                        const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                        const double *sup1_, const double *sup2_,
                        int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {
  if (a_prior[0] == 0.0 && b_prior[0] == 0.0)   /* no prior: the copy without the prior tests */
    papillon_core(a, b, 0.0, 0.0, *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1.0, 0, 0, cost,
                  lastTau, bestCost, numberCandidate);
  else
    papillon_core(a, b, a_prior[0], b_prior[0], *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1.0, 0, 1, cost,
                  lastTau, bestCost, numberCandidate);
}

void papillon_decay(const double *a, const double *b, const int *n_, const double *penalty_, const double *decay_,
                    int *lastTau, double *bestCost, int *numberCandidate) {
  if (*decay_ == 1.0)   /* no decay: the plain gaussian copy, same results as papillon_generic */
    papillon_core(a, b, 0.0, 0.0, *n_, *penalty_, 0.0, 0.0, 0.0, 0.0, 1.0, 0, 0, cost_gaussian_generic,
                  lastTau, bestCost, numberCandidate);
  else
    papillon_core(a, b, 0.0, 0.0, *n_, *penalty_, 0.0, 0.0, 0.0, 0.0, *decay_, 1, 0, cost_gaussian_generic,
                  lastTau, bestCost, numberCandidate);
}

/*
================================================================================================================================
MINIMUM SEGMENT LENGTH VERSIONS: op_minl, pelt_minl, papillon_minl
================================================================================================================================
Write m = min_l, and s for the endpoint solved at a given step (bestCost[s], lastTau[s]).

ADMISSIBLE LAST CHANGES. tau can be the last change for endpoint s when
  - bestCost[tau] is itself feasible: tau = 0 or tau >= m, and
  - the last segment (tau, s] is long enough: s - tau >= m.
So endpoints 1..m-1 are infeasible (bestCost = INFINITY, lastTau = -1), endpoints m..2m-1
only admit tau = 0 (a single segment), and the first split, (0, m] + (m, 2m], appears at 2m.

DELAYED INSERTION. Candidate c joins the list only when it becomes admissible, i.e. at the end
of step c + m - 1, ready for step c + m. The list at step s thus holds candidates <= s - m and
the minimisation never sees an inadmissible candidate. Endpoints m..2m-1 need no special case:
the list contains 0 alone until candidate m arrives for step 2m. Candidates 1..m-1 never enter.

DELAYED PRUNING. The pruning argument -- if F(tau) + C(tau, c) > F(c), then c beats tau at every
later endpoint s, because C(tau, s) >= C(tau, c) + C(c, s) -- needs the path through c to exist,
i.e. s >= c + m. Pruning tau against the endpoint just solved would therefore be unsafe for the
next m-1 endpoints. Here tau is only ever pruned against a candidate c that is admissible from
the next endpoint to be solved, using the segment (tau, c] and F(c) rather than the current
endpoint. This costs one extra cost evaluation per candidate (cheap with prefix sums), since
the value computed for the minimisation is for a different endpoint.

With m = 1 the schedule collapses to the unconstrained one, and the three functions return
the same results as op_generic / pelt_generic / papillon_generic.
*/

/* Shared start: prefix sums, candidate list holding {0}, infeasible endpoints 1..m-1. */
static void minl_init(const double *a, const double *b, int n, int m,
                      double *cumA, double *cumB, int *next, int *lastTau, double *bestCost) {
  int i;
  prefix_sums(a, n, cumA);
  prefix_sums(b, n, cumB);
  for (i = 0; i < n + 2; i++) next[i] = -1;   /* +1 guard slot, see CANDIDATE LIST note */
  next[0] = 0;
  bestCost[0] = 0.0;
  lastTau[0] = 0;
  for (i = 1; i < m && i <= n; i++) { bestCost[i] = INFINITY; lastTau[i] = -1; }
}


/*
--------------------------------------------------------------------------------------------------------------------------------
OP_MINL: no pruning, only delayed insertion
--------------------------------------------------------------------------------------------------------------------------------
*/
void op_minl(const double *a, const double *b, const double *a_prior, const double *b_prior,
             const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
             const double *sup1_, const double *sup2_, const int *minl_,
             int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {

  const double penalty = *penalty_, mini = *mini_, maxi = *maxi_;
  const double sup1 = *sup1_, sup2 = *sup2_;
  const double ap = a_prior[0], bp = b_prior[0];
  const int n = *n_;
  int s, iTau, tau;

  double *cumA = (double *)malloc((n + 1) * sizeof(double));
  double *cumB = (double *)malloc((n + 1) * sizeof(double));
  int *next = (int *)malloc((n + 2) * sizeof(int));
  const int m = (*minl_ < 1) ? 1 : *minl_;
  minl_init(a, b, n, m, cumA, cumB, next, lastTau, bestCost);

  for (s = m; s <= n; s++) {
    const double cA = cumA[s], cB = cumB[s];
    double best = INFINITY;
    int lt = -1;

    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      const double ic = bestCost[tau] + cost(cA - cumA[tau] + ap, cB - cumB[tau] + bp, mini, maxi, sup1, sup2);
      if (ic < best) { best = ic; lt = tau; }
      iTau = tau + 1;
    }
    bestCost[s] = best + penalty;
    lastTau[s] = lt;

    const int cNew = s + 1 - m;               /* admissible from step s + 1 on */
    if (cNew >= m) next[iTau] = cNew;
  }

  *numberCandidate = count_candidates(next);
  free(cumA); free(cumB); free(next);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
PELT_MINL: delayed insertion + PELT pruning against the newest admissible candidate
--------------------------------------------------------------------------------------------------------------------------------
At step s the newest admissible candidate is t = s - m (inserted at the end of step s - 1). In a
single pass each candidate tau is first tested against t, on the segment (tau, t], and removed
if F(tau) + C(tau, t) > F(t); otherwise it enters the minimisation for s, on the segment (tau, s].
For m = 1 this is exactly pelt_generic's deferred test against the previous step.
*/
void pelt_minl(const double *a, const double *b, const double *a_prior, const double *b_prior,
               const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
               const double *sup1_, const double *sup2_, const int *minl_,
               int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {

  const double penalty = *penalty_, mini = *mini_, maxi = *maxi_;
  const double sup1 = *sup1_, sup2 = *sup2_;
  const double ap = a_prior[0], bp = b_prior[0];
  const int n = *n_;
  int s, iTau, tau;

  double *cumA = (double *)malloc((n + 1) * sizeof(double));
  double *cumB = (double *)malloc((n + 1) * sizeof(double));
  int *next = (int *)malloc((n + 2) * sizeof(int));
  const int m = (*minl_ < 1) ? 1 : *minl_;
  minl_init(a, b, n, m, cumA, cumB, next, lastTau, bestCost);

  for (s = m; s <= n; s++) {
    const double cA = cumA[s], cB = cumB[s];
    const int t = s - m;                       /* newest admissible candidate */
    const bool pruneStep = (t >= m);           /* no new candidate before step 2m */
    const double tA = cumA[t], tB = cumB[t], Ft = bestCost[t];
    double best = INFINITY;
    int lt = -1;

    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      /* PELT test against t, on (tau, t], with the cost without the prior; t itself is skipped (empty segment) */
      if (pruneStep && tau != t &&
          bestCost[tau] + cost(tA - cumA[tau], tB - cumB[tau], mini, maxi, sup1, sup2) > Ft) {   /* no prior */
        next[iTau] = next[tau + 1];
        continue;
      }
      /* minimisation for s, on (tau, s] */
      const double ic = bestCost[tau] + cost(cA - cumA[tau] + ap, cB - cumB[tau] + bp, mini, maxi, sup1, sup2);
      if (ic < best) { best = ic; lt = tau; }
      iTau = tau + 1;
    }
    bestCost[s] = best + penalty;
    lastTau[s] = lt;

    const int cNew = s + 1 - m;
    if (cNew >= m) next[iTau] = cNew;
  }

  *numberCandidate = count_candidates(next);
  free(cumA); free(cumB); free(next);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
PAPILLON_MINL: delayed insertion + papillon pruning run at the endpoint of the candidate
about to be inserted
--------------------------------------------------------------------------------------------------------------------------------
PASS 1 is the minimisation for s. PASS 2 is papillon_generic's pass 2, run at endpoint
c = s + 1 - m (the candidate about to be inserted, admissible from step s + 1) instead of s:
bestCost[c], lastTau[c], and means / costs on segments (tau, c]. Removals therefore take effect
from step s + 1 = c + m on, the first endpoint at which c itself is admissible. Candidate c is
appended after PASS 2, with the bounds that pass computed for it.

ONE CHANGE TO THE BOUNDS OF c. In papillon_generic, the bounds of a new candidate c are the range
of the means of (tau, c] over tauNew = lastTau[c] and every survivor tau > tauNew. Each such tau
corresponds to an alternative segmentation where change c is moved back to tau. With a minimum
length, that move is only legal if the previous segment (tauNew, tau] still has length >= m, so
only tau == tauNew or tau >= tauNew + m contribute here. Including the illegal ones makes the
bounds too wide, and papillon then prunes candidates that are still optimal. This was confirmed
empirically: without the restriction, papillon_minl returned suboptimal segmentations on random
data; with it, it matched op_minl at every endpoint over ~20,000 randomised configurations
(Gaussian and Poisson, min_l up to 60). The restriction is justified by this move argument and
by those tests, not by a formal proof. For m = 1 it reduces to tau > tauNew, i.e. exactly
papillon_generic.
*/
void papillon_minl(const double *a, const double *b, const double *a_prior, const double *b_prior,
                   const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                   const double *sup1_, const double *sup2_, const int *minl_,
                   int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {

  const double penalty = *penalty_, mini = *mini_, maxi = *maxi_;
  const double sup1 = *sup1_, sup2 = *sup2_;
  const double ap = a_prior[0], bp = b_prior[0];
  const int n = *n_;
  int s, iTau, tau;

  double *cumA = (double *)malloc((n + 1) * sizeof(double));
  double *cumB = (double *)malloc((n + 1) * sizeof(double));
  int *next = (int *)malloc((n + 2) * sizeof(int));
  const int m = (*minl_ < 1) ? 1 : *minl_;
  minl_init(a, b, n, m, cumA, cumB, next, lastTau, bestCost);

  double *boundLow  = (double *)calloc(n + 1, sizeof(double));
  double *boundHigh = (double *)calloc(n + 1, sizeof(double));
  bool *boundLowSta  = (bool *)calloc(n + 1, sizeof(bool));
  bool *boundHighSta = (bool *)calloc(n + 1, sizeof(bool));
  /* geometric rule only if the effective penalty penalty + min Omega is positive (see the note at the top) */
  const bool geom = (ap == 0.0 && bp == 0.0) || penalty + cost(ap, bp, mini, maxi, sup1, sup2) > 0;

  for (s = m; s <= n; s++) {
    const double cA = cumA[s], cB = cumB[s];
    double best = INFINITY;
    int lt = -1;

    /* PASS 1: minimisation for s */
    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      const double ic = bestCost[tau] + cost(cA - cumA[tau] + ap, cB - cumB[tau] + bp, mini, maxi, sup1, sup2);
      if (ic < best) { best = ic; lt = tau; }
      iTau = tau + 1;
    }
    bestCost[s] = best + penalty;
    lastTau[s] = lt;

    const int c = s + 1 - m;                    /* candidate to insert, admissible from s + 1 */
    if (c < m) continue;                        /* no new candidate before step 2m - 1 */

    /* PASS 2: papillon pruning at endpoint c, then insertion of c */
    const double tA = cumA[c], tB = cumB[c], Fc = bestCost[c];
    const int tauNew = lastTau[c];
    const double asNew = tA - cumA[tauNew], bsNew = tB - cumB[tauNew];
    double curMean;
    if (asNew == 0) curMean = (bsNew >= 0) ? INFINITY : -INFINITY;
    else curMean = bsNew / asNew;
    double bl = curMean, bh = curMean;

    iTau = 0;
    while (next[iTau] >= 0) {
      tau = next[iTau];
      bool lo = boundLowSta[tau], hi = boundHighSta[tau];
      /* PELT test against c, with the cost of (tau, c] without the prior */
      const double ic = bestCost[tau] + cost(tA - cumA[tau], tB - cumB[tau], mini, maxi, sup1, sup2);
      if (ic > Fc) { lo = true; hi = true; }

      double cm = 0.0;
      if (tau != 0) {   /* tau 0 has no meaningful bounds, excluded as in papillon_generic */
        const double as = tA - cumA[tau], bs = tB - cumB[tau];
        if (as == 0) cm = (bs >= 0) ? INFINITY : -INFINITY;
        else cm = bs / as;
        if (geom) {
          lo = lo || (boundLow[tau] <= cm);
          hi = hi || (boundHigh[tau] >= cm);
        }
      }
      boundLowSta[tau] = lo; boundHighSta[tau] = hi;

      if (lo && hi) {
        next[iTau] = next[tau + 1];            /* prune */
      } else {
        if (tau >= tauNew + m) {               /* legal move of c back to tau contributes to the bounds of c */
          if (cm < bl) bl = cm;
          if (cm > bh) bh = cm;
        }
        iTau = tau + 1;
      }
    }
    boundLow[c] = bl;
    boundHigh[c] = bh;
    next[iTau] = c;
  }

  *numberCandidate = count_candidates(next);
  free(cumA); free(cumB); free(next);
  free(boundLow); free(boundHigh); free(boundLowSta); free(boundHighSta);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
DISPATCH WRAPPERS (.C()/ctypes-safe entry points)
--------------------------------------------------------------------------------------------------------------------------------
*/
void op_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                          double *penalty_, double *mini_, double *maxi_,
                          double *sup1_, double *sup2_,
                          int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  op_generic(a, b, a_prior, b_prior, n_, penalty_, mini_, maxi_, sup1_, sup2_,
             lastTau, bestCost, cost, numberCandidate);
}

void pelt_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                            double *penalty_, double *mini_, double *maxi_,
                            double *sup1_, double *sup2_,
                            int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  pelt_generic(a, b, a_prior, b_prior, n_, penalty_, mini_, maxi_, sup1_, sup2_,
               lastTau, bestCost, cost, numberCandidate);
}

void papillon_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                                 double *penalty_, double *mini_, double *maxi_,
                                 double *sup1_, double *sup2_,
                                 int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  papillon_generic(a, b, a_prior, b_prior, n_, penalty_, mini_, maxi_, sup1_, sup2_,
                    lastTau, bestCost, cost, numberCandidate);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
DISPATCH WRAPPERS -- minimum segment length versions
--------------------------------------------------------------------------------------------------------------------------------
*/
void op_minl_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                      double *penalty_, double *mini_, double *maxi_,
                      double *sup1_, double *sup2_, int *minl_,
                      int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  op_minl(a, b, a_prior, b_prior, n_, penalty_, mini_, maxi_, sup1_, sup2_, minl_,
          lastTau, bestCost, cost, numberCandidate);
}

void pelt_minl_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                        double *penalty_, double *mini_, double *maxi_,
                        double *sup1_, double *sup2_, int *minl_,
                        int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  pelt_minl(a, b, a_prior, b_prior, n_, penalty_, mini_, maxi_, sup1_, sup2_, minl_,
            lastTau, bestCost, cost, numberCandidate);
}

void papillon_minl_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                            double *penalty_, double *mini_, double *maxi_,
                            double *sup1_, double *sup2_, int *minl_,
                            int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
  cost_fn cost = cost_from_type(type_cost[0]);
  if (cost == NULL) return;
  papillon_minl(a, b, a_prior, b_prior, n_, penalty_, mini_, maxi_, sup1_, sup2_, minl_,
                lastTau, bestCost, cost, numberCandidate);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
DISPATCH WRAPPERS -- exponential decay versions (gaussian cost; a_i = weights, b_i = a_i y_i)
--------------------------------------------------------------------------------------------------------------------------------
*/
void op_decay_dispatch(double *a, double *b, int *n_, double *penalty_, double *decay_,
                       int *lastTau, double *bestCost, int *numberCandidate) {
  op_decay(a, b, n_, penalty_, decay_, lastTau, bestCost, numberCandidate);
}

void pelt_decay_dispatch(double *a, double *b, int *n_, double *penalty_, double *decay_,
                         int *lastTau, double *bestCost, int *numberCandidate) {
  pelt_decay(a, b, n_, penalty_, decay_, lastTau, bestCost, numberCandidate);
}

void papillon_decay_dispatch(double *a, double *b, int *n_, double *penalty_, double *decay_,
                             int *lastTau, double *bestCost, int *numberCandidate) {
  papillon_decay(a, b, n_, penalty_, decay_, lastTau, bestCost, numberCandidate);
}

/*
--------------------------------------------------------------------------------------------------------------------------------
BACKTRACKING: changepoints from lastTau, in increasing order (out needs room for n entries)
--------------------------------------------------------------------------------------------------------------------------------
Walking the path in R costs a few microseconds per changepoint, more than the DP itself when there are tens of thousands.
*/
void backtrack_dispatch(int *lastTau, int *n_, int *out, int *k_) {
  int k = 0, tau = lastTau[*n_], i;
  while (tau > 0) { out[k++] = tau; tau = lastTau[tau]; }
  for (i = 0; i < k / 2; i++) { const int tmp = out[i]; out[i] = out[k - 1 - i]; out[k - 1 - i] = tmp; }
  *k_ = k;
}

/*
--------------------------------------------------------------------------------------------------------------------------------
NEGATIVE BINOMIAL DISPERSION, as gfpop and dust estimate it
--------------------------------------------------------------------------------------------------------------------------------
The estimate that gfpop applies inside gfpop(type = "negbin") (main.cpp, no way to pass another phi) and that dust applies
in data_normalization_1D(type = "negbin") (preProcessing.cpp): the y are cut into k = n / window complete windows (the
incomplete last one is dropped) and phi is the average over windows of mean^2 / (variance - mean), the moment estimate of
the size, with the sums taken in the same order as theirs. Both use window = 100. A window that is not over-dispersed
(variance <= mean) gives a negative or infinite term, kept as they keep it, so phi can come out negative or infinite;
phi = NAN when n < window (k = 0), where gfpop divides the data by NaN. *phi_ is the output.
*/
void negbin_dispersion_dispatch(double *y, int *n_, int *window_, double *phi_) {
  const unsigned int window = (unsigned int)*window_, k = (unsigned int)*n_ / window;
  double disp = 0.0;
  for (unsigned int j = 0; j < k; j++) {
    double mean = 0.0, variance = 0.0;
    for (unsigned int i = j * window; i < (j + 1) * window; i++) mean = mean + y[i];
    mean = mean / window;
    for (unsigned int i = j * window; i < (j + 1) * window; i++) variance = variance + (y[i] - mean) * (y[i] - mean);
    variance = variance / (window - 1);
    disp = disp + (mean * mean / (variance - mean));
  }
  *phi_ = (k == 0) ? NAN : disp / k;
}






/*
 --------------------------------------------------------------------------------------------------------------------------------
 PAPILLON FUNCTION, DENSE ARRAYS: papillon_dense_generic
 --------------------------------------------------------------------------------------------------------------------------------
 Same algorithm and same results as papillon_generic (plain model, gamma = 1, any cost): lastTau, bestCost and
 numberCandidate are identical, bit for bit. Only the storage of the live candidates changes, plus two details below.
 
 DENSE ARRAYS. papillon_core keeps the live candidates in a linked list (next[]) over arrays of size n + 1 indexed by tau,
 so every pass jumps around memory. Here the nc live candidates sit in the first nc entries of dense arrays, in increasing
 tau, together with what each one needs:
 cand[k]    its position tau
 cA_[k]     cumA[tau]          cB_[k]     cumB[tau]          F_[k]      bestCost[tau]
 bLow_[k]   boundLow[tau]      bHigh_[k]  boundHigh[tau]     sLow_[k]   boundLowSta[tau]   sHigh_[k]  boundHighSta[tau]
 Every pass then reads memory sequentially, with a for loop instead of a while over next[]. PASS 1 computes the cost of
 every candidate into a contiguous buffer ic_[0..nc-1], then takes the first strict minimum (as papillon_core does).
 PASS 2 is papillon_core's fused pass 2; survivors are written back to the front of the arrays (compaction, order kept)
 and the new candidate t is appended at the end.
 
 RUNNING SUMS. A segment (tau, t] only needs cumA[t] - cumA[tau]; cumA[tau] is stored with the candidate, and cumA[t] is
 the running sum of a[0..t-1]. So no prefix-sum arrays: two running totals, built with the same additions in the same
 order as prefix_sums, hence the same values.
 
 NO CANDIDATE. If every cost is NaN or +INFINITY, lastTau[t] = -1 as in papillon_core, and the bounds of t are taken from
 candidate 0 instead of reading position -1.
 
 INLINED COST. papillon_dense_generic takes any cost_fn, through a pointer, like papillon_generic.
 papillon_dense_generic_dispatch instead calls the core with a constant cost function for each type_cost, so the cost is
 inlined in the loops; papillon_generic_dispatch passes it through a pointer (cost_from_type). At n = 2^20 (4 segments,
 penalty 2 log n, gcc -O2), against papillon_generic_dispatch: dense with the cost by pointer x1.18 (gauss), x1.22
 (poisson), x1.12 (bernoulli), x1.01 (gamma), x1.07 (negbin); dense with the cost inlined x1.39, x1.22, x1.13, x1.15, x1.09.
 
 Bit-for-bit identity was checked on 25,000 random configurations (the five costs, weights, priors, penalties 0..1e6) at
 -O2, and under AddressSanitizer/UBSan. One exception: when the compiler may fuse multiplications and additions (FMA:
 x86-64 with -march=native, or ARM), the inlined cost can be rounded differently from the separately compiled one. Seen
 for negbin only: last-bit differences (relative gap in the final cost <= 6e-16), and a tie between two segmentations
 broken the other way in ~0.6% of runs. To get exact identity everywhere, replace the switch in
 papillon_dense_generic_dispatch by
 cost_fn cost = cost_from_type(type_cost[0]); if (cost == NULL) return; PAPILLON_DENSE_CALL(cost);
 (the speed is then the "cost by pointer" column above).
 
 CANDIDATE COUNTS. nbCand, when not NULL, receives nbCand[t - 1] = the number of candidates whose cost is computed for
 F(t), t = 1..n (the live candidates tau < t), as DUST's nb and fpop_analysis's nbCandidate. The timed entry points pass
 NULL; the core is always inlined, so the test is removed at compile time. papillon_dense_generic_count_dispatch fills it.

 Requires, from earlier in papillon_generic_c.c: CORE_INLINE, ratio() and the cost functions.
 */
CORE_INLINE void papillon_dense_core(const double *a, const double *b, double ap, double bp, int n, double penalty,
                                     double mini, double maxi, double sup1, double sup2, const int prior,
                                     cost_fn cost, int *lastTau, double *bestCost, int *numberCandidate,
                                     int *nbCand) {
  int i, k;
  
  /* at most n + 1 live candidates (0..n) */
  int    *cand   = (int *)malloc((n + 1) * sizeof(int));
  double *cA_    = (double *)malloc((n + 1) * sizeof(double));
  double *cB_    = (double *)malloc((n + 1) * sizeof(double));
  double *F_     = (double *)malloc((n + 1) * sizeof(double));
  double *bLow_  = (double *)malloc((n + 1) * sizeof(double));
  double *bHigh_ = (double *)malloc((n + 1) * sizeof(double));
  double *ic_    = (double *)malloc((n + 1) * sizeof(double));
  bool   *sLow_  = (bool *)malloc((n + 1) * sizeof(bool));
  bool   *sHigh_ = (bool *)malloc((n + 1) * sizeof(bool));
  
  /* candidate 0 */
  int nc = 1;
  cand[0] = 0; cA_[0] = 0.0; cB_[0] = 0.0; F_[0] = 0.0;
  bLow_[0] = 0.0; bHigh_[0] = 0.0; sLow_[0] = false; sHigh_[0] = false;
  bestCost[0] = 0.0;
  lastTau[0] = 0;
  
  double runA = 0.0, runB = 0.0;   /* cumA[t], cumB[t] */
  const bool has_prior = prior;   /* compile-time constant in each inlined copy (see PRIOR FLAG) */
  /* geometric rule only if the effective penalty penalty + min Omega is positive (see the note at the top) */
  const bool geom = !has_prior || penalty + cost(ap, bp, mini, maxi, sup1, sup2) > 0;
  
  for (i = 0; i < n; i++) {
    const int t = i + 1;
    runA += a[i]; runB += b[i];
    const double eA = runA, eB = runB;
    if (nbCand) nbCand[i] = nc;
    
    /* PASS 1: cost of every candidate (sequential), then the first strict minimum */
    for (k = 0; k < nc; k++) {
      ic_[k] = F_[k] + cost(eA - cA_[k] + ap, eB - cB_[k] + bp, mini, maxi, sup1, sup2);
    }
    double best = INFINITY;
    int kb = -1;
    for (k = 0; k < nc; k++) {
      if (ic_[k] < best) { best = ic_[k]; kb = k; }
    }
    best += penalty;
    bestCost[t] = best;
    lastTau[t] = (kb < 0) ? -1 : cand[kb];
    
    const int kRef = (kb < 0) ? 0 : kb;
    const int tauNew = cand[kRef];
    double bl = ratio(eB - cB_[kRef], eA - cA_[kRef]), bh = bl;
    
    /* PASS 2: PELT status + geometry + removal (compaction) + bounds for t */
    int w = 0;
    for (k = 0; k < nc; k++) {
      const int tau = cand[k];
      bool lo = sLow_[k], hi = sHigh_[k];
      /* PELT test: cost of (tau, t] without the prior (see the note at the top of the file) */
      const double pc = has_prior ? F_[k] + cost(eA - cA_[k], eB - cB_[k], mini, maxi, sup1, sup2) : ic_[k];
      if (pc > best) { lo = true; hi = true; }
      
      double fm = 0.0;
      if (tau != 0) {   /* tau 0 has no meaningful bounds, never removed this way */
        fm = ratio(eB - cB_[k], eA - cA_[k]);
        if (geom) {
          lo = lo || (bLow_[k] <= fm);
          hi = hi || (bHigh_[k] >= fm);
        }
      }
      if (lo && hi) continue;                  /* prune: not copied forward */
    
    if (tau > tauNew) {                      /* survivor contributes to the bounds of t */
    if (fm < bl) bl = fm;
    if (fm > bh) bh = fm;
    }
    cand[w] = tau; cA_[w] = cA_[k]; cB_[w] = cB_[k]; F_[w] = F_[k];
    bLow_[w] = bLow_[k]; bHigh_[w] = bHigh_[k]; sLow_[w] = lo; sHigh_[w] = hi;
    w++;
    }
    
    /* new candidate t, with its bounds */
    cand[w] = t; cA_[w] = eA; cB_[w] = eB; F_[w] = best;
    bLow_[w] = bl; bHigh_[w] = bh; sLow_[w] = false; sHigh_[w] = false;
    nc = w + 1;
  }
  
  *numberCandidate = nc;
  
  free(cand); free(cA_); free(cB_); free(F_);
  free(bLow_); free(bHigh_); free(ic_); free(sLow_); free(sHigh_);
}

void papillon_dense_generic(const double *a, const double *b, const double *a_prior, const double *b_prior,
                            const int *n_, const double *penalty_, const double *mini_, const double *maxi_,
                            const double *sup1_, const double *sup2_,
                            int *lastTau, double *bestCost, cost_fn cost, int *numberCandidate) {
  if (a_prior[0] == 0.0 && b_prior[0] == 0.0)
    papillon_dense_core(a, b, 0.0, 0.0, *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 0, cost,
                        lastTau, bestCost, numberCandidate, NULL);
  else
    papillon_dense_core(a, b, a_prior[0], b_prior[0], *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1, cost,
                        lastTau, bestCost, numberCandidate, NULL);
}

/* .C() entry point, same arguments as papillon_generic_dispatch; the cost is a constant in each call, so it is inlined */
void papillon_dense_generic_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                                     double *penalty_, double *mini_, double *maxi_,
                                     double *sup1_, double *sup2_,
                                     int *lastTau, double *bestCost, int *type_cost, int *numberCandidate) {
#define PAPILLON_DENSE_CALL(cost_function)                                                                         \
  ((a_prior[0] == 0.0 && b_prior[0] == 0.0)                                                                        \
   ? papillon_dense_core(a, b, 0.0, 0.0, *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 0, cost_function,         \
                         lastTau, bestCost, numberCandidate, NULL)                                                 \
   : papillon_dense_core(a, b, a_prior[0], b_prior[0], *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1,          \
                         cost_function, lastTau, bestCost, numberCandidate, NULL))
                    switch (type_cost[0]) {
                    case 1: PAPILLON_DENSE_CALL(cost_gaussian_generic); break;
                    case 3: PAPILLON_DENSE_CALL(cost_poisson_continuous_generic); break;
                    case 4: PAPILLON_DENSE_CALL(cost_bernoulli_generic); break;
                    case 5: PAPILLON_DENSE_CALL(cost_gamma_generic); break;
                    case 6: PAPILLON_DENSE_CALL(cost_negbin_generic); break;
                    default: return;   /* unknown type_cost: do nothing, as the other dispatch wrappers */
                    }
#undef PAPILLON_DENSE_CALL
}

/* .C() entry point: papillon_dense_generic_dispatch, plus nbCand (length n), the number of candidates evaluated for each
   F(t). Separate from the timed entry point, which passes NULL. */
void papillon_dense_generic_count_dispatch(double *a, double *b, double *a_prior, double *b_prior, int *n_,
                                           double *penalty_, double *mini_, double *maxi_,
                                           double *sup1_, double *sup2_,
                                           int *lastTau, double *bestCost, int *type_cost, int *numberCandidate,
                                           int *nbCand) {
#define PAPILLON_DENSE_COUNT_CALL(cost_function)                                                                   \
  ((a_prior[0] == 0.0 && b_prior[0] == 0.0)                                                                        \
   ? papillon_dense_core(a, b, 0.0, 0.0, *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 0, cost_function,         \
                         lastTau, bestCost, numberCandidate, nbCand)                                               \
   : papillon_dense_core(a, b, a_prior[0], b_prior[0], *n_, *penalty_, *mini_, *maxi_, *sup1_, *sup2_, 1,          \
                         cost_function, lastTau, bestCost, numberCandidate, nbCand))
  switch (type_cost[0]) {
  case 1: PAPILLON_DENSE_COUNT_CALL(cost_gaussian_generic); break;
  case 3: PAPILLON_DENSE_COUNT_CALL(cost_poisson_continuous_generic); break;
  case 4: PAPILLON_DENSE_COUNT_CALL(cost_bernoulli_generic); break;
  case 5: PAPILLON_DENSE_COUNT_CALL(cost_gamma_generic); break;
  case 6: PAPILLON_DENSE_COUNT_CALL(cost_negbin_generic); break;
  default: return;
  }
#undef PAPILLON_DENSE_COUNT_CALL
}
