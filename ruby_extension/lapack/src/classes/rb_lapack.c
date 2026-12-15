#include <ruby.h>
#include "rb_blas.h"
#include "rb_lapack.h"

//Lapack class. Parent of SingleLapack, DoubleLapack

static VALUE myClass;

static VALUE lapack_initialize(int argc, VALUE *argv, VALUE obj)
{
  Matrix *matrix;
  
  rb_call_super(argc,argv);
  
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, matrix);
  matrix->class_id = myClass;
  
  return obj;
}

static VALUE lapack_to_s(VALUE obj)
{
  return rb_str_new2("Not Implemented");
}

VALUE Init_lapack(VALUE myModule, VALUE parent_class)
{
  myClass = rb_define_class_under(myModule, "Lapack", parent_class);
  rb_define_method(myClass, "initialize", lapack_initialize, -1);
  //rb_define_method(myClass, "to_s", lapack_to_s, 0);
  
  Sub_Init_lapack(myClass);
  
  Init_SingleLapack(myModule, myClass);
  Init_DoubleLapack(myModule, myClass);

  return myClass;
}


