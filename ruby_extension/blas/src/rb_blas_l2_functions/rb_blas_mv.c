#include <limits.h>
#include <stdint.h>
#include "rb_blas.h"

/* Each increment addresses a strided vector in its original storage order. */
static int mv_vector_size(int length, int increment)
{
  if (increment == 0 || increment == INT_MIN)
    rb_raise(rb_eArgError, "mv requires a nonzero increment whose magnitude fits in a BLAS integer");

  int64_t stride = increment < 0 ? -(int64_t) increment : increment;
  int64_t size = length == 0 ? 0 : 1 + (length - 1) * stride;
  if (size > INT_MAX)
    rb_raise(rb_eArgError, "mv vector storage exceeds the BLAS integer range");
  return (int) size;
}

static Matrix *mv_vector(VALUE value, int data_type, int required_size)
{
  Matrix *vector;
  TypedData_Get_Struct(value, Matrix, &ratlas_matrix_type, vector);
  if (vector->data_type != data_type)
    rb_raise(rb_eTypeError, "mv vectors must have the matrix's data type");
  if ((vector->ncols != 1 && (vector->nrows != 0 || vector->ncols != 0)) ||
      vector->nrows < required_size)
    rb_raise(rb_eArgError, "mv requires a column vector with enough elements for its increment");
  if (vector->nrows > INT_MAX - 16)
    rb_raise(rb_eArgError, "mv vector is too large for Ratlas storage");
  if (vector->nrows > 0 && !vector->data)
    rb_memerror();
  return vector;
}

static void mv_scalar(VALUE value, int data_type, double default_value, double parts[2])
{
  parts[0] = default_value;
  parts[1] = 0.0;
  if (NIL_P(value))
    return;

  if (RB_TYPE_P(value, T_COMPLEX) &&
      (data_type == Complex_t || data_type == Double_Complex_t))
  {
    parts[0] = NUM2DBL(rb_complex_real(value));
    parts[1] = NUM2DBL(rb_complex_imag(value));
  }
  else
  {
    parts[0] = NUM2DBL(value);
  }
}

/* mv(x) or mv(options, alpha, x, incx, beta, y, incy).
 * GEMV updates a copy of y so neither of the caller's vectors is modified. */
VALUE rb_blas_mv(int argc, VALUE *argv, VALUE self)
{
  VALUE options = Qnil, alpha = Qnil, vector_x;
  VALUE incx_value = Qnil, beta = Qnil, vector_y = Qnil, incy_value = Qnil;

  if (argc == 1)
    vector_x = argv[0];
  else
    rb_scan_args(argc, argv, "34", &options, &alpha, &vector_x,
                 &incx_value, &beta, &vector_y, &incy_value);

  int trans = CblasNoTrans;
  if (!NIL_P(options))
  {
    Check_Type(options, T_ARRAY);
    if (RARRAY_LEN(options) > 1)
      rb_raise(rb_eArgError, "mv accepts one transpose option for a general matrix");
    if (RARRAY_LEN(options) == 1)
      trans = NUM2INT(rb_ary_entry(options, 0));
    if (trans != CblasNoTrans && trans != CblasTrans && trans != CblasConjTrans)
      rb_raise(rb_eArgError, "mv requires NoTrans, Trans, or ConjTrans");
  }

  int incx = NIL_P(incx_value) ? 1 : NUM2INT(incx_value);
  int incy = NIL_P(incy_value) ? 1 : NUM2INT(incy_value);

  Matrix *matrix;
  TypedData_Get_Struct(self, Matrix, &ratlas_matrix_type, matrix);
  int data_type = matrix->data_type;
  if (data_type != Single_t && data_type != Double_t &&
      data_type != Complex_t && data_type != Double_Complex_t)
    rb_raise(rb_eTypeError, "mv requires a real or complex floating-point matrix");

  double a[2], b[2];
  mv_scalar(alpha, data_type, 1.0, a);
  mv_scalar(beta, data_type, 0.0, b);

  int order = matrix->cblas_order;
  int rows = matrix->nrows, cols = matrix->ncols;
  if (matrix->matrix_type != GE || rows < 0 || cols < 0 ||
      (order != CblasRowMajor && order != CblasColMajor) || matrix->data_type != data_type)
    rb_raise(rb_eArgError, "mv requires a general dense matrix");
  /* Ratlas allocates 16 extra elements and counts them in an int. */
  if ((int64_t) rows * cols > INT_MAX - 16)
    rb_raise(rb_eArgError, "mv matrix is too large for Ratlas storage");
  if (rows > 0 && cols > 0 && !matrix->data)
    rb_memerror();

  int x_size = mv_vector_size(trans == CblasNoTrans ? cols : rows, incx);
  int y_size = mv_vector_size(trans == CblasNoTrans ? rows : cols, incy);
  Matrix *x = mv_vector(vector_x, data_type, x_size);
  Matrix *y = NIL_P(vector_y) ? NULL : mv_vector(vector_y, data_type, y_size);
  int result_rows = y ? y->nrows : y_size;
  if (result_rows > INT_MAX - 16)
    rb_raise(rb_eArgError, "mv result is too large to allocate");

  VALUE result_class = rb_obj_class(y ? vector_y : self);
  VALUE result = rblas_new_instance(result_class, NULL, result_rows, 1,
                                    data_type, GE, CblasColMajor);
  Matrix *out;
  TypedData_Get_Struct(result, Matrix, &ratlas_matrix_type, out);
  if (out->nrows != result_rows || out->ncols != 1 || out->data_type != data_type)
    rb_raise(rb_eArgError, "mv result must be initialized as a compatible column vector");
  if (result_rows > 0 && !out->data)
    rb_memerror();
  if (y && result_rows > 0)
    memcpy(out->data, y->data, (size_t) result_rows * matrix->data_size);

  if (rows > 0 && cols > 0)
  {
    int lda = order == CblasRowMajor ? cols : rows;
    switch (data_type)
    {
      case Single_t:
        cblas_sgemv(order, trans, rows, cols, (float) a[0], matrix->data, lda,
                    x->data, incx, (float) b[0], out->data, incy);
        break;
      case Double_t:
        cblas_dgemv(order, trans, rows, cols, a[0], matrix->data, lda,
                    x->data, incx, b[0], out->data, incy);
        break;
      case Complex_t:
      {
        float a_single[2] = {(float) a[0], (float) a[1]};
        float b_single[2] = {(float) b[0], (float) b[1]};
        cblas_cgemv(order, trans, rows, cols, a_single, matrix->data, lda,
                    x->data, incx, b_single, out->data, incy);
        break;
      }
      case Double_Complex_t:
        cblas_zgemv(order, trans, rows, cols, a, matrix->data, lda,
                    x->data, incx, b, out->data, incy);
        break;
    }
  }

  RB_GC_GUARD(self);
  RB_GC_GUARD(vector_x);
  RB_GC_GUARD(vector_y);
  return result;
}