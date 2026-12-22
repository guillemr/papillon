/* papillon_r.c -- R interface: .Call() entry points around papillon_api.c, and their registration. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include "papillon_api.h"

static void stop_on(int status) {
  if (status == PAPILLON_ERR_ALLOC) error("papillon: not enough memory");
  if (status != PAPILLON_OK) error("papillon: no valid segmentation (check the arguments)");
}

static const double *weights_or_null(SEXP w, int n) {
  if (isNull(w)) return NULL;
  if (LENGTH(w) != n) error("papillon: weights must have the length of y");
  return REAL(w);
}

/* y, w (NULL or double, length n), then scalars: penalty, method, loss, sup1, min_seg_len, decay, prior_mean,
   prior_weight, keep_candidates */
SEXP C_papillon(SEXP y, SEXP w, SEXP penalty, SEXP method, SEXP loss, SEXP sup1, SEXP min_seg_len, SEXP decay,
                SEXP prior_mean, SEXP prior_weight, SEXP keep_candidates) {
  const int n = LENGTH(y);
  papillon_result r;
  const int status = papillon_run(REAL(y), weights_or_null(w, n), n, asReal(penalty), asInteger(method),
                                  asInteger(loss), asReal(sup1), asInteger(min_seg_len), asReal(decay),
                                  asReal(prior_mean), asReal(prior_weight), asLogical(keep_candidates) == TRUE, &r);
  stop_on(status);
  SEXP cp = PROTECT(allocVector(INTSXP, r.n_changepoints));
  SEXP means = PROTECT(allocVector(REALSXP, r.n_changepoints + 1));
  SEXP cand = PROTECT(r.candidates != NULL ? allocVector(INTSXP, n) : R_NilValue);
  for (int i = 0; i < r.n_changepoints; i++) INTEGER(cp)[i] = r.changepoints[i];
  for (int i = 0; i <= r.n_changepoints; i++) REAL(means)[i] = r.means[i];
  if (r.candidates != NULL) for (int i = 0; i < n; i++) INTEGER(cand)[i] = r.candidates[i];
  SEXP out = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(out, 0, cp);
  SET_VECTOR_ELT(out, 1, means);
  SET_VECTOR_ELT(out, 2, ScalarReal(r.cost));
  SET_VECTOR_ELT(out, 3, ScalarInteger(r.n_candidates));
  SET_VECTOR_ELT(out, 4, cand);
  papillon_result_free(&r);
  UNPROTECT(4);
  return out;
}

/* y, w, then scalars: penalty, penalty_point, baseline, method, loss, sup1, min_seg_len. Positions are 1-based. */
SEXP C_aglais(SEXP y, SEXP w, SEXP penalty, SEXP penalty_point, SEXP baseline, SEXP method, SEXP loss, SEXP sup1,
              SEXP min_seg_len) {
  const int n = LENGTH(y);
  aglais_result r;
  const int status = aglais_run(REAL(y), weights_or_null(w, n), n, asReal(penalty), asReal(penalty_point),
                                asReal(baseline), asInteger(method), asInteger(loss), asReal(sup1),
                                asInteger(min_seg_len), &r);
  stop_on(status);
  SEXP start = PROTECT(allocVector(INTSXP, r.n_collective));
  SEXP end = PROTECT(allocVector(INTSXP, r.n_collective));
  SEXP means = PROTECT(allocVector(REALSXP, r.n_collective));
  SEXP point = PROTECT(allocVector(INTSXP, r.n_point));
  for (int i = 0; i < r.n_collective; i++) {
    INTEGER(start)[i] = r.collective_start[i] + 1;
    INTEGER(end)[i] = r.collective_end[i];
    REAL(means)[i] = r.collective_means[i];
  }
  for (int i = 0; i < r.n_point; i++) INTEGER(point)[i] = r.point[i] + 1;
  SEXP out = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out, 0, start);
  SET_VECTOR_ELT(out, 1, end);
  SET_VECTOR_ELT(out, 2, means);
  SET_VECTOR_ELT(out, 3, point);
  SET_VECTOR_ELT(out, 4, ScalarReal(r.cost));
  SET_VECTOR_ELT(out, 5, ScalarInteger(r.n_candidates));
  aglais_result_free(&r);
  UNPROTECT(5);
  return out;
}

SEXP C_negbin_dispersion(SEXP y, SEXP window) {
  return ScalarReal(papillon_negbin_dispersion(REAL(y), LENGTH(y), asInteger(window)));
}

static const R_CallMethodDef call_methods[] = {
  {"C_papillon", (DL_FUNC)&C_papillon, 11},
  {"C_aglais", (DL_FUNC)&C_aglais, 9},
  {"C_negbin_dispersion", (DL_FUNC)&C_negbin_dispersion, 2},
  {NULL, NULL, 0}
};

void R_init_papillon(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
