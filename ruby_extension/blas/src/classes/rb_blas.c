#define RB_BLAS_C
//Blas class. Parent of SingleBlas, DoubleBlas, ComplexBlas and DoubleComplexBlas
#include "rb_blas.h"

static VALUE myClass;

static void rblas_mark(void *ptr)
{
  const Matrix *matrix = ptr;
  if (!matrix)
    return;
  rb_gc_mark(matrix->class_id);
  rb_gc_mark(matrix->ipiv);
}

static void rblas_free(void *ptr)
{
  Matrix *matrix = ptr;
  if (!matrix)
    return;
  free(matrix->unaligned);
  ruby_xfree(matrix);
}

static size_t rblas_memsize(const void *ptr)
{
  const Matrix *matrix = ptr;
  if (!matrix)
    return 0;
  size_t size = sizeof(Matrix);
  if (matrix->unaligned)
    size += ((size_t) matrix->nrows * matrix->ncols + 16) * matrix->data_size;
  return size;
}

const rb_data_type_t ratlas_matrix_type = {
  .wrap_struct_name = "RAtlas::Matrix",
  .function = {
    .dmark = rblas_mark,
    .dfree = rblas_free,
    .dsize = rblas_memsize,
  },
  .flags = RUBY_TYPED_FREE_IMMEDIATELY,
};

static VALUE rblas_alloc(VALUE klass)
{
  Matrix *matrix;
  VALUE obj = TypedData_Make_Struct(klass, Matrix, &ratlas_matrix_type, matrix);
  matrix->class_id = Qnil;
  matrix->ipiv = Qnil;
  return obj;
}

static VALUE rblas_init_copy(VALUE copy, VALUE orig) 
{
Matrix *orig_matrix;
Matrix *copy_matrix;
void  *ptr;
  if (copy == orig)
    return copy;
  TypedData_Get_Struct(orig, Matrix, &ratlas_matrix_type, orig_matrix);
  TypedData_Get_Struct(copy, Matrix, &ratlas_matrix_type, copy_matrix);
    
  if(copy_matrix->unaligned != NULL)
    free(copy_matrix->unaligned);
  
  if(orig_matrix->ncols && orig_matrix->nrows)
  {
    copy_matrix->unaligned = ptr = calloc((size_t)(orig_matrix->nrows * orig_matrix->ncols + 16), orig_matrix->data_size );
    copy_matrix->data = ( (size_t)ptr%16 ? (void*) ((size_t)ptr+16-((size_t)ptr%16)) : ptr );    
    MEMCPY(copy_matrix->data, orig_matrix->data, orig_matrix->data_size, orig_matrix->nrows*orig_matrix->ncols );
  }
  else
    copy_matrix->unaligned = copy_matrix->data = NULL;
  copy_matrix->nrows = orig_matrix->nrows;
  copy_matrix->ncols = orig_matrix->ncols;
  copy_matrix->data_type = orig_matrix->data_type;
  copy_matrix->data_size = orig_matrix->data_size;
  copy_matrix->cblas_order = orig_matrix->cblas_order;
  copy_matrix->matrix_type = orig_matrix->matrix_type;
  copy_matrix->ipiv = orig_matrix->ipiv;
  
  return copy;
}

static VALUE rblas_initialize(int argc, VALUE *argv, VALUE obj)
{
  Matrix *matrix;
  VALUE nrows, ncols, matrix_type, data_type, cblas_order;
  void *ptr;
  
  
  rb_scan_args(argc, argv, "14", &nrows, &ncols, &data_type, &matrix_type, &cblas_order);
  
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, matrix);

  if(TYPE(nrows) == T_FIXNUM)
  {
    matrix->class_id = myClass; //Remember how we came into this world.
    matrix->nrows =  NUM2INT(nrows);
    
    if(ncols == Qnil) //store Vectors as a 1 column motrix with nrows.
    { 
      matrix->ncols = 1;
    }
    else
      matrix->ncols =  NUM2INT(ncols);
  
    if(data_type == Qnil) //default to type double
      matrix->data_type = Double_t;
    else
      matrix->data_type = NUM2INT(data_type);
  

    if(matrix_type == Qnil) //default to type double
      matrix->matrix_type = GE;
    else
      matrix->matrix_type = NUM2INT(matrix_type);

    if(cblas_order == Qnil) //default to Col Major array storage (i.e. Fortran based array, not C)
      matrix->cblas_order = CblasColMajor;
    else
      matrix->cblas_order = NUM2INT(cblas_order);

    //!!!!!!!!!!!!  WARNING: NEED TO CHANGE THE FOLLOWING FOR BANDED and PACKED MATRIX_TYPES
    switch(matrix->data_type)
    {
      case  Double_t: matrix->data_size = sizeof(double);  break;
      case  Single_t: matrix->data_size = sizeof(float);  break;
      case  Integer_t: matrix->data_size = sizeof(int);  break;
      case  Complex_t: matrix->data_size = sizeof(float)*2;  break;
      case  Double_Complex_t: matrix->data_size = sizeof(double)*2;  break;
      default:  rb_raise(rb_eTypeError, "Unknown data type"); //need to make exception more sensible.
    }
    if(matrix->nrows && matrix->ncols)
    {
      /*intel recommends this hack to ensure 16bit alignment for doubles. It shouldn't hurt for other architectures*/
      matrix->unaligned = ptr = calloc((size_t)(matrix->nrows * matrix->ncols + 16), matrix->data_size);
      matrix->data = ( (size_t)ptr%16 ? (void*) ((size_t)ptr+16-((size_t)ptr%16)) : ptr ); 
    }
    else
      matrix->unaligned = matrix->data = NULL; //Allow a null Vector/Matrix
  }
  else //Make wild assumption that we are attempting to create a copy of another Blas object.
  {
    matrix->class_id = myClass; //Remember how we came into this world.
    matrix->data = NULL;
    return rblas_init_copy(obj, nrows);
  }
  return obj;
}

//Create a Matrix using the storage type of matrix_type, data type of data_type and
//the argv values are the array of values to store.
VALUE new_subclass_init_helper(int matrix_type, int data_type, int argc, VALUE *argv, VALUE obj)
{
  char new_argc = 5;
  VALUE *new_argv = (VALUE *) malloc(sizeof(VALUE)*new_argc);
  VALUE return_value;

  memcpy(new_argv, argv, sizeof(VALUE)*argc);
  if(argc == 1)
    new_argv[1] = Qnil;
  new_argv[2] = INT2FIX(data_type);
  new_argv[3] = INT2FIX(matrix_type);
  new_argv[4] = INT2FIX(CblasColMajor);
  //Assume default of row major.
  return_value = rb_call_super(new_argc, new_argv);
  free(new_argv);
  return return_value;
}

//Creates a Blas class,
//if c_array is not NULL, then it sets the data field of the Blas class to a copy of c_array.
VALUE rblas_new_instance( VALUE self, void *c_array, int nrows, int ncols,  int data_type, int matrix_type, int cblas_order)
{
  char argc = 5;
  VALUE argv[] = { INT2FIX(nrows), INT2FIX(ncols),  INT2FIX(data_type), INT2FIX(matrix_type), INT2FIX(cblas_order)  };
  VALUE obj;
  
  obj = rb_class_new_instance( argc, argv, self); //new instance of this class.
  
  if( c_array != NULL )
  {
    Matrix *m;
    TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
    memcpy(m->data, c_array, m->data_size*nrows*ncols );
  }
  
  return obj;
}


static VALUE rblas_row_major_matrix_intialize(int argc, VALUE *argv, VALUE obj)
{ //Note that this still stores the array in the row or column major form defined in initialize()
  VALUE new_matrix = Qnil;
  Matrix *m;
  int i,c;
  int ncols = 0;
  VALUE* row_dataPtr ; //we know the bounds, so work with the row data values.
  int data_type;
  int matrix_type;
  int cblas_order;
  
  if(argc < 2)
    rb_raise (rb_eRuntimeError, "too few arguments (got %d. expected 2 or more)", argc);
    
  matrix_type = NUM2INT(argv[0]); //first argument is the matrix_type.
  data_type = NUM2INT(argv[1]); //secand argument is the data_type.
  cblas_order = CblasColMajor; //We want the internal storage to match the fortran default. Ruby need not know:)

  if(argc == 2 || (argc == 3 && argv[2] == Qnil) )
  {
    new_matrix = rblas_new_instance( obj, NULL, 0, 0, data_type, matrix_type, cblas_order);   
  }
  else
  {
    for(i = 2; i < argc; i++)
    {   
      if (TYPE(argv[i]) == T_ARRAY) //then this is Matrix.
      { 
        //row_dataPtr = RARRAY(argv[i])->ptr; //we know the bounds, so work with the col data values.
        row_dataPtr = RARRAY_PTR(argv[i]); //we know the bounds, so work with the col data values.
        if(ncols == 0)
        {
          //ncols = RARRAY(argv[i])->len; 
          ncols = (int) RARRAY_LEN(argv[i]); 
          new_matrix = rblas_new_instance( obj, NULL, argc - 2, ncols, data_type, matrix_type, cblas_order);
          TypedData_Get_Struct(new_matrix, Matrix, &ratlas_matrix_type, m);
        }
        //else if(ncols != RARRAY(argv[i])->len)
	      else if(ncols != (int) RARRAY_LEN(argv[i]))
          rb_raise(rb_eRuntimeError, "Number of Columns in Matrix varied"); //need to make exception more sensible.
  
        for(c = 0; c < ncols; c++)
        {
          rb_blas_value_to_member(m, i-2, c, row_dataPtr[c]);
        }
      }
      else
      {   //Then we have a Vector
        if(ncols == 0)
        {
         ncols = 1;
         new_matrix = rblas_new_instance( obj, NULL, argc - 2 , ncols, data_type, matrix_type, CblasColMajor); //store Vector as a Fortran Column
         TypedData_Get_Struct(new_matrix, Matrix, &ratlas_matrix_type, m);
        }
        else if(ncols != 1)
          rb_raise(rb_eRuntimeError, "Number of columns in Vector varied"); //need to make exception more sensible.

        rb_blas_value_to_member(m, i-2, 0, argv[i]);
      }
    }
  }
  
  return new_matrix;
}

static VALUE rblas_column_major_matrix_intialize(int argc, VALUE *argv, VALUE obj)
{ //Note that this still stores the array in the row or column major form defined in initialize()
  VALUE new_matrix = Qnil;
  Matrix *m;
  int i,r;
  int nrows = 0;
  VALUE* col_dataPtr ; //we know the bounds, so work with the row data values.
  int data_type;
  int matrix_type;
  int cblas_order;
  
  if(argc < 2)
    rb_raise (rb_eRuntimeError, "too few arguments (expected at least 2)");
    
  matrix_type = NUM2INT(argv[0]);   //first argument is the matrix_type.
  data_type = NUM2INT(argv[1]); //second argument is the data_type.
  cblas_order = CblasColMajor; //We want the internal storage to match the fortran default. Ruby need not know:)
  
  if(argc == 2 || (argc == 3 && argv[2] == Qnil))
  {
    new_matrix = rblas_new_instance( obj, NULL, 0, 0, data_type, matrix_type, cblas_order);   
  }
  else
  {  
	  for(i = 2; i < argc; i++)
    {   
      if (TYPE(argv[i]) == T_ARRAY) //then this is Matrix.
      { 
        //col_dataPtr = RARRAY(argv[i])->ptr; //we know the bounds, so work with the col data values.
        col_dataPtr = RARRAY_PTR(argv[i]); //we know the bounds, so work with the col data values.

        if(nrows == 0)
        {
          //nrows = RARRAY(argv[i])->len; 
          nrows = (int) RARRAY_LEN(argv[i]); 
          new_matrix = rblas_new_instance( obj, NULL, nrows, argc - 2, data_type, matrix_type, CblasColMajor);
          TypedData_Get_Struct(new_matrix, Matrix, &ratlas_matrix_type, m);
        }
        //else if(nrows != RARRAY(argv[i])->len)
	      else if(nrows != (int) RARRAY_LEN(argv[i]))
          rb_raise(rb_eRuntimeError, "Number of rows in Matrix varied"); //need to make exception more sensible.
  
        for(r = 0; r < nrows; r++)
        {
          rb_blas_value_to_member(m, r, i-2,  col_dataPtr[r]);
        }
      }
      else
      {   //Then we have a Vector, which we store as a row
        if(nrows == 0)
        {
         //ncols = 1;
         new_matrix = rblas_new_instance( obj, NULL, argc - 2, 1, data_type, matrix_type, CblasColMajor); //store Vector as a row, not a column
         TypedData_Get_Struct(new_matrix, Matrix, &ratlas_matrix_type, m);
        }
        else if(nrows != 1)
          rb_raise(rb_eRuntimeError, "Number of rows in Vector varied"); //need to make exception more sensible.

        rb_blas_value_to_member(m,  i-2, 0,  argv[i]);
      }
    }
  }  
  return new_matrix;
}


VALUE new_row_major_matrix_helper(int matrix_type, int data_type, int argc, VALUE *argv, VALUE obj)
{
  int new_argc = argc + 2;
  VALUE *new_argv = (VALUE *) malloc(sizeof(VALUE)*new_argc);
  
  memcpy(&new_argv[2], argv, sizeof(VALUE)*argc);
  new_argv[0] = INT2FIX(matrix_type);
  new_argv[1] = INT2FIX(data_type);
  //Assume default of row major.
  return rblas_row_major_matrix_intialize(new_argc, new_argv, obj);
}

VALUE new_column_major_matrix_helper(int matrix_type, int data_type, int argc, VALUE *argv, VALUE obj)
{
  int new_argc = argc + 2;
  VALUE *new_argv = (VALUE *) malloc(sizeof(VALUE)*new_argc);

  memcpy(&new_argv[2], argv, sizeof(VALUE)*argc);
  new_argv[0] = INT2FIX(matrix_type);
  new_argv[1] = INT2FIX(data_type);
  //Assume default of row major.
  return rblas_column_major_matrix_intialize(new_argc, new_argv, obj);
}


static VALUE rblas_rows(VALUE obj) 
{
  Matrix *m;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  return INT2FIX(m->nrows);
}

static VALUE rblas_columns(VALUE obj) 
{
  Matrix *m;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  return INT2FIX(m->ncols);
}

static VALUE rblas_data_size(VALUE obj)
{
  Matrix *m;
  
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  return INT2FIX(m->data_size);  
}

static VALUE rblas_data_type(VALUE obj)
{
  Matrix *m;
  
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  return INT2FIX(m->data_type);  
}


static VALUE rblas_get_by_index(int argc, VALUE *argv, VALUE obj)
{
  VALUE row,  col;
  Matrix *m;
  int the_row;
  int the_col;

  rb_scan_args(argc, argv, "11",   &row, &col);
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  
  the_row = NUM2INT(row);
  if(col == Qnil)
    the_col = 0;
  else
    the_col = NUM2INT(col);
  
  if( the_row < 0 || the_row >= m->nrows)
    rb_raise(rb_eRuntimeError, "Row value out of bounds"); //need to make exception more sensible.
  if( the_col < 0 || the_col >= m->ncols)
    rb_raise(rb_eRuntimeError, "Col value out of bounds"); //need to make exception more sensible.

  return rb_blas_member_to_value(m, the_row, the_col);
}

static VALUE rblas_set_by_index(int argc, VALUE *argv, VALUE obj) 
{
  VALUE row,  col,  value;
  Matrix *m;
  int the_row;
  int the_col;

  rb_scan_args(argc, argv, "21",   &row, &col, &value);
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  
  the_row = NUM2INT(row);
  if(value == Qnil)
  {
    value = col;
    the_col = 0;
  }
  else
    the_col = NUM2INT(col);
  
  if( the_row < 0 || the_row >= m->nrows)
    rb_raise(rb_eRuntimeError, "Row value out of bounds"); //need to make exception more sensible.
  if( the_col < 0 || the_col >= m->ncols)
    rb_raise(rb_eRuntimeError, "Col value out of bounds"); //need to make exception more sensible.

  rb_blas_value_to_member(m, the_row, the_col, value);
  return value;
}

static VALUE rblas_each_by_row(VALUE obj)
{
  Matrix *m;
  int r,c;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  for(r = 0; r < m->nrows; r++)
    for(c = 0; c < m->ncols; c++)
    { //yield the double at [r,c], and give the row number, and column number.
      rb_yield(  rb_blas_member_to_value(m, r, c) );
    } 
  return Qnil; 
}

//Yeilding each row as an RBlas one row Matrix, and the row index
//Unless, there is only one row, and then it returns the values.

static VALUE rblas_each_row(VALUE obj) 
{
  Matrix *m;
  int c,r;
  void *row_data;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  

  if(m->ncols >= 1)
  {
    if((row_data = calloc(m->ncols, m->data_size)) == NULL)
      rb_raise(rb_eRuntimeError, "Can't allocate memory"); //need to make exception more sensible.
        
    for(r = 0; r < m->nrows; r++)
    {
      for(c = 0; c < m->ncols; c++)
      {
        rb_blas_get_member((char *)row_data + (c * m->data_size), m, r, c);
      }
      rb_yield( rb_ary_new3( 2, rblas_new_instance( m->class_id, row_data,  m->ncols, 1, m->data_type, m->matrix_type, m->cblas_order), INT2FIX(r) ) );
    } 
  
    free(row_data);
  }
  return Qnil;  
}



static VALUE rblas_each_by_row_with_index(VALUE obj)
{
  Matrix *m;
  int r,c;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  for(r = 0; r < m->nrows; r++)
    for(c = 0; c < m->ncols; c++)
    { //yield the double at [r,c], and give the row number, and column number.
      rb_yield( rb_ary_new3( 3, rb_blas_member_to_value(m, r, c), INT2FIX(r), INT2FIX(c) ) );
    } 
  return Qnil; 
}


static VALUE rblas_each_by_col(VALUE obj)
{
  Matrix *m;
  int r,c;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  for(c = 0; c < m->ncols; c++)
    for(r = 0; r < m->nrows; r++)
    { //yield the double at [r,c]
      rb_yield( rb_blas_member_to_value(m, r, c)  );
    } 
  return Qnil; 
}

//Yeilding each column as an RBlas one row Matrix, and the column index
//Unless, there is only one column, and then it returns the values.
static VALUE rblas_each_col(VALUE obj)
{
  Matrix *m;
  int c,r;
  void *column_data;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  if(m->ncols >= 1)
  {
    if((column_data = calloc(m->nrows, m->data_size)) == NULL)
      rb_raise(rb_eRuntimeError, "Can't allocate memory"); //need to make exception more sensible.
        
    for(c = 0; c < m->ncols; c++)
    {
      for(r = 0; r < m->nrows; r++)
      {
        rb_blas_get_member((char *)column_data + (r * m->data_size), m, r, c);
      }
      rb_yield( rb_assoc_new(rblas_new_instance( m->class_id, column_data, m->nrows, 1,  m->data_type, m->matrix_type, m->cblas_order), INT2FIX(c) ) );
    } 
  
    free(column_data);
  }
  return Qnil;  
}

static VALUE rblas_each_by_col_with_index(VALUE obj)
{
  Matrix *m;
  int r,c;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  for(c = 0; c < m->ncols; c++)
    for(r = 0; r < m->nrows; r++)
    { //yield the double at [r,c], and give the row number, and column number.
      rb_yield( rb_ary_new3( 3, rb_blas_member_to_value(m, r, c), INT2FIX(r), INT2FIX(c) ) );
    } 
  return Qnil; 
}

static VALUE rblas_to_a(VALUE obj)
{
  Matrix *m;
  int r,c;
  VALUE matrix_array, row_array;
  
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  
  matrix_array = rb_ary_new2(m->nrows); //we will add an array[ncols] per row.
  
  if(m->ncols == 1) //a vector, so just store it in the matrix_array
  {
    for(r = 0; r < m->nrows; r++)
      rb_ary_store(matrix_array, r, rb_blas_member_to_value(m, r, 0) );
  }
  else
  {
    for(r = 0; r < m->nrows; r++)
    {
      row_array = rb_ary_new2(m->ncols); //create an array to hold this row.
      rb_ary_store(matrix_array, r, row_array); //add the row to the matrix array.

      for(c = 0; c < m->ncols; c++)
      { 
        rb_ary_store(row_array, c, rb_blas_member_to_value(m, r, c) ); //add in each column element of this row
      } 
    }
  }
  
  return matrix_array;
}

static VALUE rblas_to_s(VALUE obj)
{
  Matrix *m;
  int r,c;
  char buffer[64];
  VALUE s;
 
  TypedData_Get_Struct(obj, Matrix, &ratlas_matrix_type, m);
  
  if(m->ncols == 1) //a vector, so just store it in the matrix_array
  {
    s = rb_str_new2("[ ");
    for(r = 0; r < m->nrows; r++)
    {
      rb_blas_member_to_s(buffer, sizeof(buffer), m, r, 0);
      rb_str_cat(s, buffer, strlen(buffer) );
      if(r != m->nrows-1)
        rb_str_cat(s, ", ", 2 );
    }
  }
  else
  {
    s = rb_str_new2("[\n");
    for(r = 0; r < m->nrows; r++)
    {
      rb_str_cat(s, "  [ ", 4 );
      for(c = 0; c < m->ncols; c++)
      { 
        rb_blas_member_to_s(buffer, sizeof(buffer), m, r, c);
        rb_str_cat(s, buffer, strlen(buffer) );
        if(c != m->ncols-1)
          rb_str_cat(s, ", ", 2 );
      } 
      rb_str_cat(s, " ]\n", 3 ); 
    }
  }
  rb_str_cat(s, "]", 1 );
  return s;
}


// This is called when the Ruby interpreter loads this C extension.
// The part after "Init_" is the name of the C extension specified
// in extconf.rb, not the name of the C source file.

VALUE Init_blas(VALUE myModule) 
{
  (void) rb_require( "complex" );
  // Create a Ruby class in this module.
  // rb_cObject is defined in ruby.h
  
  myClass = rb_define_class_under(myModule, "Blas", rb_cObject);
  rb_define_alloc_func(myClass, rblas_alloc); 
  // The first and second arguments are the dimensions of the Matrix, nrows , ncolumns.
  // the third arg is optional and is the data type i.e. Double_t(default), Single_t, Integer_t, Double_Complex_t, Complex_t
  // The last arg is optional and is the matrix_type. i.e. GB, GE (default), HB, HE, HP, SB, SP, SY, TB, TP, TR, US 
  rb_define_method(myClass, "initialize", rblas_initialize, -1);
  rb_define_method(myClass, "initialize_copy", rblas_init_copy, 1);

  // Add a class method to the Ruby class.
  // Create a Matrix, given an array of row arrays, or an Array of elements for the Vector
  // The first arg is the data type to us in C. Double_t, Single_t, Integer_t, Double_Complex_t, Complex_t
  // The first arg is the matrix_type. i.e. GB, GE, HB, HE, HP, SB, SP, SY, TB, TP, TR, US 
  // the second is the data type i.e. Double_t, Single_t, Integer_t, Double_Complex_t, Complex_t
  rb_define_module_function(myClass, "rows", rblas_row_major_matrix_intialize, -1); 
  rb_define_module_function(myClass, "elements", rblas_row_major_matrix_intialize, -1);
  // create a matrix given an array of column arrays
  // Will also create a Vector if given an array of elements, rather than of arrays.
  // The first arg is the matrix_type. i.e. GB, GE, HB, HE, HP, SB, SP, SY, TB, TP, TR, US 
  // the second is the data type i.e. Double_t, Single_t, Integer_t, Double_Complex_t, Complex_t
  rb_define_module_function(myClass, "columns", rblas_column_major_matrix_intialize, -1);


  // Add an instance method to the Ruby class.

  rb_define_method(myClass, "rows", rblas_rows, 0);
  rb_define_alias(myClass, "nrows",  "rows");
  rb_define_method(myClass, "columns", rblas_columns, 0);
  rb_define_alias(myClass, "ncols",  "columns");

  rb_define_method(myClass, "data_size", rblas_data_size, 0);
  rb_define_method(myClass, "data_type", rblas_data_type, 0);
  
  rb_define_method(myClass, "[]", rblas_get_by_index, -1);
  rb_define_method(myClass, "get", rblas_get_by_index, -1);
  rb_define_method(myClass, "[]=", rblas_set_by_index, -1);
  rb_define_method(myClass, "set", rblas_set_by_index, -1);

  rb_define_method(myClass, "each_row", rblas_each_row, 0);
  rb_define_method(myClass, "each_col", rblas_each_col, 0);
  rb_define_method(myClass, "each_by_row", rblas_each_by_row, 0);
  rb_define_alias( myClass, "each",  "each_by_row");
  rb_define_method(myClass, "each_by_row_with_index", rblas_each_by_row_with_index, 0);
  rb_define_method(myClass, "each_by_col", rblas_each_by_col, 0);
  rb_define_method(myClass, "each_by_col_with_index", rblas_each_by_col_with_index, 0);
  
  //Couple of hacks to test the matrix results are in bounds.
  //The intent is to get the same behaviour as testing a scalar is in bounds.
  rb_define_method(myClass, "abs", rb_blas_abs, 0); //returns abs values of the array elements for testing results are in bounds.
  rb_define_method(myClass, "within_bound", rb_blas_within_bound, 2); 
  rb_define_method(myClass, "==", rb_blas_eql, 1);  
  rb_define_method(myClass, "*", rb_blas_times, 1); 
  
  rb_define_method(myClass, "to_a", rblas_to_a, 0); //returns a ruby array from the matrix.
  rb_define_method(myClass, "to_s", rblas_to_s, 0); //returns a ruby string.
  
  //Class constants for use in creating the Matrix
  rb_define_const( myClass, "Double_t", INT2FIX(Double_t) );
  rb_define_const( myClass, "Single_t", INT2FIX(Single_t) );
  rb_define_const( myClass, "Integer_t", INT2FIX(Integer_t) );
  rb_define_const( myClass, "Complex_t", INT2FIX(Complex_t) );
  rb_define_const( myClass, "Double_Complex_t", INT2FIX(Double_Complex_t) );
  rb_define_const( myClass, "D", INT2FIX(Double_t) );
  rb_define_const( myClass, "S", INT2FIX(Single_t) );
  rb_define_const( myClass, "I", INT2FIX(Integer_t) );
  rb_define_const( myClass, "C", INT2FIX(Complex_t) );
  rb_define_const( myClass, "Z", INT2FIX(Double_Complex_t) );
  
  //Class constants from the cblas.h definitions.
  rb_define_const( myClass, "GB", INT2FIX(GB));
  rb_define_const( myClass, "GE", INT2FIX(GE));
  rb_define_const( myClass, "General_Banded", INT2FIX(GB));
  rb_define_const( myClass, "General", INT2FIX(GE));
  
  rb_define_const( myClass, "HB", INT2FIX(HB));
  rb_define_const( myClass, "HE", INT2FIX(HE));
  rb_define_const( myClass, "HP", INT2FIX(HP));
  rb_define_const( myClass, "Hermitian_Banded", INT2FIX(HB));
  rb_define_const( myClass, "Hermitian", INT2FIX(HE));
  rb_define_const( myClass, "Hermitian_Packed", INT2FIX(HP));
  
  rb_define_const( myClass, "SB", INT2FIX(SB));
  rb_define_const( myClass, "SY", INT2FIX(SY));
  rb_define_const( myClass, "SP", INT2FIX(SP));
  rb_define_const( myClass, "Symmetric_banded", INT2FIX(SB));
  rb_define_const( myClass, "Symmetric", INT2FIX(SY));
  rb_define_const( myClass, "Symmetric_Packed", INT2FIX(SP));
  
  rb_define_const( myClass, "TB", INT2FIX(TB));
  rb_define_const( myClass, "TR", INT2FIX(TR));
  rb_define_const( myClass, "TP", INT2FIX(TP));
  rb_define_const( myClass, "Triangular_Banded", INT2FIX(TB));
  rb_define_const( myClass, "Triangular", INT2FIX(TR));
  rb_define_const( myClass, "Triangular_Packed", INT2FIX(TP));

  rb_define_const( myClass, "RowMajor", INT2FIX(CblasRowMajor));
  rb_define_const( myClass, "ColMajor", INT2FIX(CblasColMajor));
  
  rb_define_const( myClass, "NoTrans", INT2FIX(CblasNoTrans));
  rb_define_const( myClass, "Trans", INT2FIX(CblasTrans));
  rb_define_const( myClass, "TransA", INT2FIX(CblasTrans));
  rb_define_const( myClass, "ConjTrans", INT2FIX(CblasConjTrans));
  rb_define_const( myClass, "TransB", INT2FIX(CblasConjTrans));
#ifdef RATLAS_FLEXIBLAS
  rb_define_const(myClass, "AtlasConj", INT2FIX(CblasConjNoTrans));
#else
  rb_define_const( myClass, "AtlasConj", INT2FIX(AtlasConj));
#endif
  rb_define_const( myClass, "Upper", INT2FIX(CblasUpper));
  rb_define_const( myClass, "Lower", INT2FIX(CblasLower));
  rb_define_const( myClass, "NonUnit", INT2FIX(CblasNonUnit));
  rb_define_const( myClass, "Unit", INT2FIX(CblasUnit));
  rb_define_const( myClass, "Left", INT2FIX(CblasLeft));
  rb_define_const( myClass, "Right", INT2FIX(CblasRight));
  
  Sub_Init_blas_l1(myClass);
  Sub_Init_blas_l2(myClass);
  Sub_Init_blas_l3(myClass);

  Init_IntegerBlas(myModule, myClass);
  Init_SingleBlas(myModule, myClass);
  Init_DoubleBlas(myModule, myClass);
  Init_ComplexBlas(myModule, myClass);
  Init_DoubleComplexBlas(myModule, myClass);
  
  return myClass;
}

