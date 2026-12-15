// This is called when the Ruby interpreter loads this C extension.
// The part after "Init_" is the name of the C extension specified
// in extconf.rb, not the name of the C source file.
#include "rb_rotg.h"

static VALUE myClass;


static VALUE rblas_Rotg_initialize(int argc, VALUE *argv, VALUE obj)
{
  return obj;
}

VALUE Init_Rotg(VALUE myModule) 
{
  // Create a Ruby class in this module.
  // rb_cObject is defined in ruby.h
  
  myClass = rb_define_class_under(myModule, "Rotg", rb_cObject);
  rb_define_method(myClass, "initialize", rblas_Rotg_initialize, -1);

  Init_srotg( myModule, myClass ) ;
  Init_drotg( myModule, myClass ) ;
  Init_crotg( myModule, myClass ) ;
  Init_zrotg( myModule, myClass ) ;
  Init_srotmg( myModule, myClass );
  Init_drotmg( myModule, myClass ) ;

  return myClass;
  
}