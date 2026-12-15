#ifndef RB_LAPACK_F77_H
#define RB_LAPACK_F77_H

#include <stddef.h>

/* Fedora's LAPACK uses 32-bit integers. Matrix data is stored in native
 * precision, with interleaved real and imaginary components for complex data.
 * The Fortran ABI passes the length of GETRS's TRANS argument at the end. */
#define DECLARE_LAPACK(prefix) \
  void prefix##gesv_(const int *n, const int *nrhs, void *a, const int *lda, \
                     int *ipiv, void *b, const int *ldb, int *info); \
  void prefix##getrf_(const int *m, const int *n, void *a, const int *lda, \
                      int *ipiv, int *info); \
  void prefix##getrs_(const char *trans, const int *n, const int *nrhs, \
                      const void *a, const int *lda, const int *ipiv, \
                      void *b, const int *ldb, int *info, size_t trans_len);

DECLARE_LAPACK(s)
DECLARE_LAPACK(d)
DECLARE_LAPACK(c)
DECLARE_LAPACK(z)

#undef DECLARE_LAPACK
#endif
