/* _core.c -- Python interface: the entry points of papillon_api.c, called from papillon_cpt/_api.py.
   Arrays are passed as contiguous float64 buffers (numpy arrays) and returned as bytes (int32 or float64),
   which _api.py turns into numpy arrays. The GIL is released while the dynamic programming runs. */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <limits.h>
#include <string.h>

#include "papillon_api.h"

/* a contiguous one-dimensional float64 buffer, or NULL for None (if allowed) */
static int get_doubles(PyObject *obj, Py_buffer *view, int allow_none) {
  view->obj = NULL;
  if (obj == Py_None && allow_none) return 0;
  if (PyObject_GetBuffer(obj, view, PyBUF_C_CONTIGUOUS | PyBUF_FORMAT) < 0) return -1;
  const char *f = view->format;
  if (view->ndim != 1 || view->itemsize != (Py_ssize_t)sizeof(double) || f == NULL ||
      !(strcmp(f, "d") == 0 || strcmp(f, "<d") == 0 || strcmp(f, "=d") == 0)) {
    PyBuffer_Release(view);
    view->obj = NULL;
    PyErr_SetString(PyExc_TypeError, "expected a contiguous one-dimensional float64 array");
    return -1;
  }
  if (view->shape[0] >= INT_MAX) {
    PyBuffer_Release(view);
    view->obj = NULL;
    PyErr_SetString(PyExc_ValueError, "the series is too long");
    return -1;
  }
  return 0;
}

static void release(Py_buffer *view) {
  if (view->obj != NULL) PyBuffer_Release(view);
}

static PyObject *raise_status(int status) {
  if (status == PAPILLON_ERR_ALLOC) return PyErr_NoMemory();
  PyErr_SetString(PyExc_ValueError, "papillon: no valid segmentation (check the arguments)");
  return NULL;
}

static PyObject *bytes_of(const void *p, Py_ssize_t n, size_t size) {
  return PyBytes_FromStringAndSize(n > 0 ? (const char *)p : "", n * (Py_ssize_t)size);
}

/* papillon(y, w, penalty, method, loss, sup1, min_seg_len, decay, prior_mean, prior_weight, keep_candidates)
   -> (changepoints: int32 bytes, means: float64 bytes, cost, n_candidates, candidates: int32 bytes or None) */
static PyObject *core_papillon(PyObject *self, PyObject *args) {
  PyObject *yo, *wo;
  double penalty, sup1, decay, prior_mean, prior_weight;
  int method, loss, min_seg_len, keep_candidates;
  (void)self;
  if (!PyArg_ParseTuple(args, "OOdiididddp", &yo, &wo, &penalty, &method, &loss, &sup1, &min_seg_len, &decay,
                        &prior_mean, &prior_weight, &keep_candidates))
    return NULL;
  Py_buffer y, w;
  if (get_doubles(yo, &y, 0) < 0) return NULL;
  if (get_doubles(wo, &w, 1) < 0) { release(&y); return NULL; }
  const int n = (int)y.shape[0];
  if (w.obj != NULL && w.shape[0] != y.shape[0]) {
    release(&y); release(&w);
    PyErr_SetString(PyExc_ValueError, "weights must have the length of y");
    return NULL;
  }
  papillon_result r;
  int status;
  Py_BEGIN_ALLOW_THREADS
  status = papillon_run((const double *)y.buf, w.obj != NULL ? (const double *)w.buf : NULL, n, penalty, method, loss,
                        sup1, min_seg_len, decay, prior_mean, prior_weight, keep_candidates, &r);
  Py_END_ALLOW_THREADS
  release(&y); release(&w);
  if (status != PAPILLON_OK) return raise_status(status);
  PyObject *cand;
  if (r.candidates != NULL) {
    cand = bytes_of(r.candidates, n, sizeof(int));
  } else {
    Py_INCREF(Py_None);
    cand = Py_None;
  }
  PyObject *out = Py_BuildValue("(NNdiN)", bytes_of(r.changepoints, r.n_changepoints, sizeof(int)),
                                bytes_of(r.means, r.n_changepoints + 1, sizeof(double)), r.cost, r.n_candidates,
                                cand);
  papillon_result_free(&r);
  return out;
}

/* aglais(y, w, penalty, penalty_point, baseline, method, loss, sup1, min_seg_len)
   -> (start, end, means, point, cost, n_candidates); start, end and point are 0-based int32 bytes */
static PyObject *core_aglais(PyObject *self, PyObject *args) {
  PyObject *yo, *wo;
  double penalty, penalty_point, baseline, sup1;
  int method, loss, min_seg_len;
  (void)self;
  if (!PyArg_ParseTuple(args, "OOdddiidi", &yo, &wo, &penalty, &penalty_point, &baseline, &method, &loss, &sup1,
                        &min_seg_len))
    return NULL;
  Py_buffer y, w;
  if (get_doubles(yo, &y, 0) < 0) return NULL;
  if (get_doubles(wo, &w, 1) < 0) { release(&y); return NULL; }
  const int n = (int)y.shape[0];
  if (w.obj != NULL && w.shape[0] != y.shape[0]) {
    release(&y); release(&w);
    PyErr_SetString(PyExc_ValueError, "weights must have the length of y");
    return NULL;
  }
  aglais_result r;
  int status;
  Py_BEGIN_ALLOW_THREADS
  status = aglais_run((const double *)y.buf, w.obj != NULL ? (const double *)w.buf : NULL, n, penalty, penalty_point,
                      baseline, method, loss, sup1, min_seg_len, &r);
  Py_END_ALLOW_THREADS
  release(&y); release(&w);
  if (status != PAPILLON_OK) return raise_status(status);
  PyObject *out = Py_BuildValue("(NNNNdi)", bytes_of(r.collective_start, r.n_collective, sizeof(int)),
                                bytes_of(r.collective_end, r.n_collective, sizeof(int)),
                                bytes_of(r.collective_means, r.n_collective, sizeof(double)),
                                bytes_of(r.point, r.n_point, sizeof(int)), r.cost, r.n_candidates);
  aglais_result_free(&r);
  return out;
}

/* negbin_dispersion(y, window) -> float */
static PyObject *core_negbin_dispersion(PyObject *self, PyObject *args) {
  PyObject *yo;
  int window;
  (void)self;
  if (!PyArg_ParseTuple(args, "Oi", &yo, &window)) return NULL;
  Py_buffer y;
  if (get_doubles(yo, &y, 0) < 0) return NULL;
  const double phi = papillon_negbin_dispersion((const double *)y.buf, (int)y.shape[0], window);
  release(&y);
  return PyFloat_FromDouble(phi);
}

static PyMethodDef core_methods[] = {
  {"papillon", core_papillon, METH_VARARGS, "Optimal partitioning with papillon, PELT or no pruning."},
  {"aglais", core_aglais, METH_VARARGS, "Collective and point anomalies (CAPA model)."},
  {"negbin_dispersion", core_negbin_dispersion, METH_VARARGS, "Dispersion of the negative binomial loss."},
  {NULL, NULL, 0, NULL}
};

static struct PyModuleDef core_module = {
  PyModuleDef_HEAD_INIT, "_core", "C core of papillon_cpt (see papillon_api.h).", -1, core_methods,
  NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC PyInit__core(void) { return PyModule_Create(&core_module); }
