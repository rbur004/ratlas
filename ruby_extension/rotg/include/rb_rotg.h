#ifndef RB_ROTG_H
#define RB_ROTG_H
#include "rb_blas.h"

typedef struct sRotg //single precision version
{
  float r, z, c, s;
} sRotg;

typedef struct dRotg //double precision version
{
  double r, z, c, s;
} dRotg;

typedef struct cRotg //single precision imaginary version
{
  float r[2], z[2], c, s[2];
} cRotg;

typedef struct zRotg //double precision imaginary version
{
  double r[2], z[2], c, s[2];
} zRotg;

typedef struct sRotmg //single precision modified plane rotation
{
  float d1, d2, x1, y1, param[5]; 
} sRotmg;

typedef struct dRotmg //double precision modified plane rotation
{
  double d1, d2, x1, y1, param[5]; 
} dRotmg;

extern const rb_data_type_t ratlas_srotg_type;
extern const rb_data_type_t ratlas_drotg_type;
extern const rb_data_type_t ratlas_srotmg_type;
extern const rb_data_type_t ratlas_drotmg_type;

VALUE Init_Rotg(VALUE myModule);

void Init_srotg(VALUE myModule, VALUE parent_class) ;
void Init_drotg(VALUE myModule, VALUE parent_class) ;
void Init_crotg(VALUE myModule, VALUE parent_class) ;
void Init_zrotg(VALUE myModule, VALUE parent_class) ;
void Init_srotmg(VALUE myModule, VALUE parent_class);
void Init_drotmg(VALUE myModule, VALUE parent_class) ;

#endif //RB_ROTG_H