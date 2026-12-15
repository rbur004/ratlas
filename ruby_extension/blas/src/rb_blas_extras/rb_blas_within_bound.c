#include "rb_blas.h"

//Checks that each member of the matrix is < bound.
//Used for testing of results against known outcome.
VALUE rb_blas_within_bound(VALUE self, VALUE expected, VALUE bound)
{
  Matrix *m, *n;
  ID subtract = rb_intern("-");
  ID absolute_value = rb_intern("abs");
  ID less_or_equal = rb_intern("<=");

  TypedData_Get_Struct(self, Matrix, &ratlas_matrix_type, m);
  TypedData_Get_Struct(expected, Matrix, &ratlas_matrix_type, n);

  if(m->nrows != n->nrows || m->ncols != n->ncols)
  {
    return Qfalse;
  }
  for (int r = 0; r < m->nrows; r++)
  {
    for (int c = 0; c < m->ncols; c++)
    {
      VALUE actual = rb_blas_member_to_value(m, r, c);
      VALUE reference = rb_blas_member_to_value(n, r, c);
      VALUE difference = rb_funcall(actual, subtract, 1, reference);
      VALUE magnitude = rb_funcall(difference, absolute_value, 0);
      if (!RTEST(rb_funcall(magnitude, less_or_equal, 1, bound)))
        return Qfalse;
    }
  }
  return Qtrue;
}
