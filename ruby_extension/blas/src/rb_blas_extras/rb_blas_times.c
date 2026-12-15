#include "rb_blas.h"

/*Need to decide what this is. A dot or cross product?*/
VALUE rb_blas_times(VALUE self, VALUE multiplier)
{
  char argc = 1;
  VALUE argv[] = { multiplier };
  Matrix *dx, *dy;
  
  switch(TYPE(multiplier))
  {
  case T_FIXNUM:
  case T_BIGNUM:
  case T_FLOAT:
    TypedData_Get_Struct(self, Matrix, &ratlas_matrix_type, dx);
    if(dx->ncols == 1)
      return rb_blas_xscal(argc, argv, self); //Vector * Scalar
    else
      rb_raise(rb_eRuntimeError, "Matrix * Scalar not implemented");
  default:
    TypedData_Get_Struct(self, Matrix, &ratlas_matrix_type, dx);
    TypedData_Get_Struct(multiplier, Matrix, &ratlas_matrix_type, dy);
    if(dx->ncols == 1)
    {
      if(dy->ncols == 1)
        return rb_blas_xdot(argc, argv, self ); //Vector * Vector (dot product)
      else
        rb_raise(rb_eRuntimeError, "Vector * Matrix not implemented");
    }
    else
    {      
      rb_raise(rb_eRuntimeError, "Matrix * Vector and Matrix * Matrix not implemented");
#ifdef gotaroundtoit      
      if(dy->ncols == 1)
        return rb_blas_xtrmv(argc,argv, self); //Matrix * Vector
      else
        return rb_blas_xtrmm(argc,argv, self); //Matrix * Matrix
#endif
    }  
  }
  return Qnil; //Never reaches here.
}
