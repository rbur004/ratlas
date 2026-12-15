#include "rb_blas.h"

VALUE rb_atlas_xset_mod(int argc, VALUE *argv, VALUE self)
{
  Matrix *dx;
  VALUE value, incx_value, n_value;
  float single[2] = {1.0f, 0.0f};
  double dbl[2] = {1.0, 0.0};
  const void *scalar;

  rb_scan_args(argc, argv, "12", &value, &incx_value, &n_value);
  TypedData_Get_Struct(self, Matrix, &ratlas_matrix_type, dx);

  if (dx == NULL || dx->ncols != 1)
    rb_raise(rb_eRuntimeError, "Self is not a Vector");

  int incx = NIL_P(incx_value) ? 1 : NUM2INT(incx_value);
  int n = NIL_P(n_value) ? dx->nrows : NUM2INT(n_value);

  switch (dx->data_type)
  {
    case Single_t:
      if (!NIL_P(value))
        single[0] = (float) NUM2DBL(value);
      scalar = single;
      break;
    case Double_t:
      if (!NIL_P(value))
        dbl[0] = NUM2DBL(value);
      scalar = dbl;
      break;
    case Complex_t:
      if (!NIL_P(value))
      {
        single[0] = (float) NUM2DBL(rb_funcall(value, rb_intern("real"), 0));
        single[1] = (float) NUM2DBL(rb_funcall(value, rb_intern("imag"), 0));
      }
      scalar = single;
      break;
    case Double_Complex_t:
      if (!NIL_P(value))
      {
        dbl[0] = NUM2DBL(rb_funcall(value, rb_intern("real"), 0));
        dbl[1] = NUM2DBL(rb_funcall(value, rb_intern("imag"), 0));
      }
      scalar = dbl;
      break;
    default:
      rb_raise(rb_eRuntimeError, "Invalid data_type (%d) in Matrix", dx->data_type);
  }

  size_t stride = (size_t) (incx < 0 ? -(long long) incx : incx);
  if (n > 0 && (dx->nrows == 0 || (stride && (size_t) (n - 1) > (size_t) (dx->nrows - 1) / stride)))
    rb_raise(rb_eArgError, "Vector length and increment exceed the available elements");

  for (int index = 0; index < n; index++)
    memcpy((char *) dx->data + index * stride * dx->data_size, scalar, dx->data_size);

  return self;
}
