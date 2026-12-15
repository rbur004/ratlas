# frozen_string_literal: true

# RDoc declarations for methods registered by the native Ratlas extension.

if false
  # The Ruby interface to Ratlas matrices, vectors, and numerical routines.
  module RAtlas

    # Base class for Ratlas matrices and column vectors. Matrix indices
    # start at zero. The usual constructors store matrices in column-major
    # order.
    #
    # Data type constants are +S+ for single precision, +D+ for double
    # precision, +I+ for integers, +C+ for single-precision complex, and +Z+
    # for double-precision complex. Use +GE+ for general dense matrices.
    #
    # For Level 1 vector methods, use operands of matching precision. When
    # passing a stride, supply a count and enough storage for all selected
    # elements. The generic matrix-vector method #mv checks those dimensions
    # and increments.
    class Blas
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1, data_type = D, matrix_type = GE, order = ColMajor) -> Blas
      #
      # Allocates zero-filled storage. Pass +RowMajor+ or +ColMajor+ to
      # choose the native memory layout. Typed subclasses supply the
      # element type for the ordinary dimension-based constructor.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(GE, data_type, *row_arrays) -> Blas
      #   rows(GE, data_type, *values) -> Blas
      #
      # Builds a general matrix from equally sized row arrays or a column
      # vector from scalar arguments. The default native storage order is
      # column-major.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(GE, data_type, *entries) -> Blas
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(GE, data_type, *column_arrays) -> Blas
      #
      # Builds a matrix from equally sized column arrays. Scalar arguments
      # build a column vector.

      ##
      # :method: rows
      # :call-seq:
      #   rows -> Integer
      #
      # Returns the number of rows.

      ##
      # :method: nrows
      # :call-seq:
      #   nrows -> Integer
      #
      # Alias for #rows.

      ##
      # :method: columns
      # :call-seq:
      #   columns -> Integer
      #
      # Returns the number of columns. A vector has one column.

      ##
      # :method: ncols
      # :call-seq:
      #   ncols -> Integer
      #
      # Alias for #columns.

      ##
      # :method: data_size
      # :call-seq:
      #   data_size -> Integer
      #
      # Returns the size of one stored element in bytes. A complex element
      # includes both its real and imaginary components.

      ##
      # :method: data_type
      # :call-seq:
      #   data_type -> Integer
      #
      # Returns the storage type constant, one of +S+, +D+, +I+, +C+, or
      # +Z+.

      ##
      # :method: []
      # :call-seq:
      #   self[row] -> Numeric
      #   self[row, column] -> Numeric
      #
      # Reads the element at a zero-based index. A single index reads
      # column zero. An out-of-range index raises RuntimeError.

      ##
      # :method: get
      # :call-seq:
      #   get(row, column = 0) -> Numeric
      #
      # Equivalent to indexing with +[]+.

      ##
      # :method: []=
      # :call-seq:
      #   self[row] = value
      #   self[row, column] = value
      #
      # Stores a value using the matrix's numeric type. A single index
      # writes column zero.

      ##
      # :method: set
      # :call-seq:
      #   set(row, value) -> value
      #   set(row, column, value) -> value
      #
      # Sets an individual element. For a vector fill, use #set!.

      ##
      # :method: each
      # :call-seq:
      #   each { |value| ... } -> nil
      #
      # Alias for #each_by_row.

      ##
      # :method: each_by_row
      # :call-seq:
      #   each_by_row { |value| ... } -> nil
      #
      # Yields scalar values from left to right in each row.

      ##
      # :method: each_by_col
      # :call-seq:
      #   each_by_col { |value| ... } -> nil
      #
      # Yields scalar values from top to bottom in each column.

      ##
      # :method: each_by_row_with_index
      # :call-seq:
      #   each_by_row_with_index { |value, row, column| ... } -> nil
      #
      # Yields the value and its zero-based coordinates in row order.

      ##
      # :method: each_by_col_with_index
      # :call-seq:
      #   each_by_col_with_index { |value, row, column| ... } -> nil
      #
      # Yields the value and its zero-based coordinates in column order.

      ##
      # :method: each_row
      # :call-seq:
      #   each_row { |row_vector, index| ... } -> nil
      #
      # Yields a copied row as a column vector, together with its
      # zero-based row index.

      ##
      # :method: each_col
      # :call-seq:
      #   each_col { |column_vector, index| ... } -> nil
      #
      # Yields a copied column vector and its zero-based column index.

      ##
      # :method: to_a
      # :call-seq:
      #   to_a -> Array
      #
      # Returns a flat array for a column vector or an array of row arrays
      # for a matrix.

      ##
      # :method: to_s
      # :call-seq:
      #   to_s -> String
      #
      # Formats the matrix or vector for display.

      ##
      # :method: ==
      # :call-seq:
      #   self == other -> true or false
      #
      # Compares dimensions and numeric element values with another Ratlas
      # matrix.

      ##
      # :method: abs
      # :call-seq:
      #   abs -> Blas
      #
      # Returns a matrix of elementwise magnitudes stored in the receiver's
      # numeric type.

      ##
      # :method: within_bound
      # :call-seq:
      #   within_bound(other, bound) -> true or false
      #
      # Checks whether the magnitude of each elementwise difference is at
      # most +bound+. Matrices with different dimensions return false.

      ##
      # :method: mv
      # :call-seq:
      #   mv(x) -> Blas
      #   mv(options, alpha, x, incx = 1, beta = 0, y = nil, incy = 1) -> Blas
      #
      # Computes <tt>alpha * op(A) * x + beta * y</tt> for a general dense
      # real or complex matrix. The default operation multiplies by +A+.
      # Pass +nil+, an empty array, or <tt>[Blas::NoTrans]</tt> for +A+,
      # <tt>[Blas::Trans]</tt> for its transpose, or
      # <tt>[Blas::ConjTrans]</tt> for its conjugate transpose.
      #
      # A nil +alpha+ uses 1 and a nil +beta+ uses 0. A supplied +y+
      # determines the initial contents and class of the result. Otherwise,
      # the result starts at zero and has the matrix's class. The method
      # returns a new column vector and retains padding in the output
      # storage. Signed increments must be nonzero. Both vectors must use
      # the matrix's data type and provide enough storage for the chosen
      # increments.

      ##
      # :method: axpy
      # :call-seq:
      #   axpy(y, alpha = 1, beta = 1, incx = 1, incy = 1, n = nrows) -> Blas
      #
      # Returns a copy of +y+ updated with <tt>alpha * self + beta * y</tt>
      # at the selected positions.

      ##
      # :method: axpy!
      # :call-seq:
      #   axpy!(y, alpha = 1, beta = 1, incx = 1, incy = 1, n = nrows) -> y
      #
      # Updates +y+ with <tt>alpha * self + beta * y</tt> at the selected
      # positions and returns +y+.

      ##
      # :method: +
      # :call-seq:
      #   self + other -> Blas
      #
      # Returns the sum of two compatible vectors.

      ##
      # :method: -
      # :call-seq:
      #   self - other -> Blas
      #
      # Returns the difference of two compatible vectors.

      ##
      # :method: *
      # :call-seq:
      #   self * scalar -> Blas
      #   self * vector -> Numeric
      #
      # Scales a vector by a real scalar or returns the dot product of two
      # compatible real vectors. Use #mv for a matrix-vector product.

      ##
      # :method: copy!
      # :call-seq:
      #   copy!(source, incx = 1, incy = 1, n = nrows) -> self
      #
      # Copies elements from +source+ into the receiver. +incx+ steps
      # through the receiver and +incy+ steps through the source.

      ##
      # :method: swap!
      # :call-seq:
      #   swap!(other, incx = 1, incy = 1, n = nrows) -> self
      #
      # Exchanges selected elements between the receiver and +other+.

      ##
      # :method: scal
      # :call-seq:
      #   scal(alpha, incx = 1, n = nrows) -> Blas
      #
      # Returns a new vector with selected elements multiplied by +alpha+.

      ##
      # :method: scal!
      # :call-seq:
      #   scal!(alpha, incx = 1, n = nrows) -> self
      #
      # Scales selected elements in place. A nil scale factor uses 1.

      ##
      # :method: set!
      # :call-seq:
      #   set!(value, incx = 1, n = nrows) -> self
      #
      # Fills selected elements of a floating-point or complex vector. A
      # nil value uses 1. The absolute increment determines the spacing
      # between elements.

      ##
      # :method: amax
      # :call-seq:
      #   amax(incx = 1, n = nrows) -> Integer
      #
      # Returns the zero-based BLAS index of an element with the largest
      # absolute value. For complex elements, BLAS compares the sum of the
      # absolute real and imaginary parts.

      ##
      # :method: asum
      # :call-seq:
      #   asum(incx = 1, n = nrows) -> Float
      #
      # Returns the sum of absolute values. For complex elements, each term
      # is the sum of the absolute real and imaginary parts.

      ##
      # :method: nrm2
      # :call-seq:
      #   nrm2(incx = 1, n = nrows) -> Float
      #
      # Returns the Euclidean norm. Use positive increments for portable
      # results.

      ##
      # :method: length
      # :call-seq:
      #   length(incx = 1, n = nrows) -> Float
      #
      # Alias for #nrm2. Use #nrows to get the number of entries in a
      # column vector.

      ##
      # :method: dot
      # :call-seq:
      #   dot(other, incx = 1, incy = 1, n = nrows) -> Float
      #
      # Returns the dot product of two real vectors. The complex result
      # path uses a legacy Ruby C API and is unsupported on Ruby 4.

      ##
      # :method: dotc
      # :call-seq:
      #   dotc(other, incx = 1, incy = 1, n = nrows) -> Float
      #
      # For real vectors, this is equivalent to #dot. The intended complex
      # operation conjugates the receiver, but its result path is
      # unsupported on Ruby 4.

      ##
      # :method: rot!
      # :call-seq:
      #   rot!(other, rotation, incx = 1, incy = 1, n = nrows) -> self
      #
      # Applies a real plane rotation to both vectors in place. Use
      # RAtlas::Srotg with single precision and RAtlas::Drotg with double
      # precision.

      ##
      # :method: rotm
      # :call-seq:
      #   rotm(other, rotation, incx = 1, incy = 1, n = nrows) -> self
      #
      # Applies a modified real plane rotation to both vectors in place.
      # Use RAtlas::Srotmg or RAtlas::Drotmg to match the precision.

      ##
      # :method: sv
      # :call-seq:
      #   sv(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: r
      # :call-seq:
      #   r(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: r2
      # :call-seq:
      #   r2(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: rc
      # :call-seq:
      #   rc(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: gemm
      # :call-seq:
      #   gemm(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: hemm!
      # :call-seq:
      #   hemm!(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: her2k
      # :call-seq:
      #   her2k(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: herk
      # :call-seq:
      #   herk(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: symm
      # :call-seq:
      #   symm(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: syr2k
      # :call-seq:
      #   syr2k(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: syrk
      # :call-seq:
      #   syrk(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: trmm
      # :call-seq:
      #   trmm(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.

      ##
      # :method: trsm
      # :call-seq:
      #   trsm(*args) -> self
      #
      # Reserved BLAS entry point. The current implementation returns the
      # receiver.
    end

    # Real LU factorization and linear system solves. Use a square matrix in
    # column-major storage, a right-hand side with the same number of rows
    # as the matrix, and an RAtlas::IntegerBlas pivot vector of the matrix
    # order. The typed constructors provide the default column-major layout.
    class Lapack < Blas
      ##
      # :method: xgesv
      # :call-seq:
      #   xgesv(rhs, pivots) -> Lapack
      #
      # Solves <tt>A * X = B</tt> for a square matrix and returns a copy of
      # the right-hand side containing the solution. The receiver and +rhs+
      # are used through copies. The caller's +pivots+ vector is populated
      # with LAPACK's one-based pivot indices.

      ##
      # :method: xgesv!
      # :call-seq:
      #   xgesv!(rhs, pivots) -> rhs
      #
      # Solves a square system in place. The receiver is overwritten with
      # LU factors, +rhs+ with the solution, and +pivots+ with the pivot
      # indices. Returns +rhs+. A singular matrix raises RuntimeError.

      ##
      # :method: xgetrf!
      # :call-seq:
      #   xgetrf!(pivots) -> self
      #
      # Factors a square matrix in place and writes its one-based pivot
      # indices into an integer column vector. Keep that vector for #xgetrs
      # or #xgetrs!. A singular matrix raises RuntimeError.

      ##
      # :method: xgetrs
      # :call-seq:
      #   xgetrs(rhs, pivots, transpose) -> Lapack
      #
      # Uses the current LU factors to solve a system and returns a copy of
      # +rhs+ containing the solution. Pass +Blas::NoTrans+, +Blas::Trans+,
      # or +Blas::ConjTrans+ and the pivots from the factorization.

      ##
      # :method: xgetrs!
      # :call-seq:
      #   xgetrs!(rhs, pivots, transpose) -> rhs
      #
      # Uses the current LU factors to solve a system, overwrites +rhs+,
      # and returns it. Pass the pivot vector from the factorization.

      ##
      # :method: determinant
      # :call-seq:
      #   determinant -> Numeric
      #
      # Returns zero for a singular real square matrix. For a nonsingular
      # matrix, the implementation multiplies the diagonal of the LU
      # factors. An odd number of pivot row swaps can therefore give the
      # wrong determinant sign.
    end

    # Matrix or vector of single-precision real numbers.
    class SingleBlas < Blas
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> SingleBlas
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> SingleBlas
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> SingleBlas
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> SingleBlas
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> SingleBlas
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Matrix or vector of double-precision real numbers.
    class DoubleBlas < Blas
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> DoubleBlas
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> DoubleBlas
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> DoubleBlas
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> DoubleBlas
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> DoubleBlas
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Matrix or vector of single-precision complex numbers. Indexed reads
    # return Ruby Complex values.
    class ComplexBlas < Blas
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> ComplexBlas
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> ComplexBlas
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> ComplexBlas
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> ComplexBlas
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> ComplexBlas
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Matrix or vector of double-precision complex numbers. Indexed reads
    # return Ruby Complex values.
    class DoubleComplexBlas < Blas
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> DoubleComplexBlas
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> DoubleComplexBlas
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> DoubleComplexBlas
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> DoubleComplexBlas
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> DoubleComplexBlas
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Matrix or vector of C integers. LAPACK pivot vectors use this class.
    class IntegerBlas < Blas
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> IntegerBlas
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> IntegerBlas
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> IntegerBlas
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> IntegerBlas
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> IntegerBlas
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Single-precision real matrix or vector for LAPACK.
    class SingleLapack < Lapack
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> SingleLapack
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> SingleLapack
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> SingleLapack
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> SingleLapack
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> SingleLapack
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Double-precision real matrix or vector for LAPACK.
    class DoubleLapack < Lapack
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(nrows, ncols = 1) -> DoubleLapack
      #
      # Allocates a zero-filled matrix or column vector of this class.

      ##
      # :singleton-method: []
      # :call-seq:
      #   self[*entries] -> DoubleLapack
      #
      # Builds a matrix from row arrays or a column vector from scalar
      # arguments.

      ##
      # :singleton-method: rows
      # :call-seq:
      #   rows(*row_arrays) -> DoubleLapack
      #
      # Builds from row arrays. Scalar arguments build a column vector.

      ##
      # :singleton-method: elements
      # :call-seq:
      #   elements(*entries) -> DoubleLapack
      #
      # Alias for ::rows.

      ##
      # :singleton-method: columns
      # :call-seq:
      #   columns(*column_arrays) -> DoubleLapack
      #
      # Builds from column arrays. Scalar arguments build a column vector.
    end

    # Base class for parameters used by the real plane rotation routines.
    class Rotg
    end

    # Single-precision real plane rotation parameters for RAtlas::Blas#rot!.
    class Srotg < Rotg
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(a, b) -> Srotg
      #   new(r, z, c, s) -> Srotg
      #
      # Computes rotation parameters from two real values, or stores four
      # supplied parameters.

      ##
      # :method: r
      # :call-seq:
      #   r -> Float
      #
      # Returns the resulting rotated value.

      ##
      # :method: r=
      # :call-seq:
      #   self.r = value
      #
      # Sets the resulting rotated value.

      ##
      # :method: z
      # :call-seq:
      #   z -> Float
      #
      # Returns the auxiliary rotation parameter.

      ##
      # :method: z=
      # :call-seq:
      #   self.z = value
      #
      # Sets the auxiliary rotation parameter.

      ##
      # :method: c
      # :call-seq:
      #   c -> Float
      #
      # Returns the cosine parameter.

      ##
      # :method: c=
      # :call-seq:
      #   self.c = value
      #
      # Sets the cosine parameter.

      ##
      # :method: s
      # :call-seq:
      #   s -> Float
      #
      # Returns the sine parameter.

      ##
      # :method: s=
      # :call-seq:
      #   self.s = value
      #
      # Sets the sine parameter.

      ##
      # :method: to_a
      # :call-seq:
      #   to_a -> Array
      #
      # Returns <tt>[r, z, c, s]</tt> .

      ##
      # :method: to_s
      # :call-seq:
      #   to_s -> String
      #
      # Formats the rotation parameters for display.
    end

    # Double-precision real plane rotation parameters for RAtlas::Blas#rot!.
    class Drotg < Rotg
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(a, b) -> Drotg
      #   new(r, z, c, s) -> Drotg
      #
      # Computes rotation parameters from two real values, or stores four
      # supplied parameters.

      ##
      # :method: r
      # :call-seq:
      #   r -> Float
      #
      # Returns the resulting rotated value.

      ##
      # :method: r=
      # :call-seq:
      #   self.r = value
      #
      # Sets the resulting rotated value.

      ##
      # :method: z
      # :call-seq:
      #   z -> Float
      #
      # Returns the auxiliary rotation parameter.

      ##
      # :method: z=
      # :call-seq:
      #   self.z = value
      #
      # Sets the auxiliary rotation parameter.

      ##
      # :method: c
      # :call-seq:
      #   c -> Float
      #
      # Returns the cosine parameter.

      ##
      # :method: c=
      # :call-seq:
      #   self.c = value
      #
      # Sets the cosine parameter.

      ##
      # :method: s
      # :call-seq:
      #   s -> Float
      #
      # Returns the sine parameter.

      ##
      # :method: s=
      # :call-seq:
      #   self.s = value
      #
      # Sets the sine parameter.

      ##
      # :method: to_a
      # :call-seq:
      #   to_a -> Array
      #
      # Returns <tt>[r, z, c, s]</tt> .

      ##
      # :method: to_s
      # :call-seq:
      #   to_s -> String
      #
      # Formats the rotation parameters for display.
    end

    # Single-precision complex rotation parameter class. Its complex
    # argument and result conversions have Ruby 4 compatibility limitations.
    class Crotg < Rotg
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(a, b) -> Crotg
      #   new(r, z, c, s) -> Crotg
      #
      # Legacy complex rotation constructor. The complex argument
      # conversion is unsupported on Ruby 4.
    end

    # Double-precision complex rotation parameter class. Its complex
    # argument and result conversions have Ruby 4 compatibility limitations.
    class Zrotg < Rotg
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(a, b) -> Zrotg
      #   new(r, z, c, s) -> Zrotg
      #
      # Legacy complex rotation constructor. The complex argument
      # conversion is unsupported on Ruby 4.
    end

    # Single-precision modified real plane rotation parameters for
    # RAtlas::Blas#rotm.
    class Srotmg < Rotg
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(d1, d2, x1, y1) -> Srotmg
      #
      # Computes modified rotation parameters from four real arguments.

      ##
      # :method: d1
      # :call-seq:
      #   d1 -> Float
      #
      # Returns the first diagonal parameter.

      ##
      # :method: d1=
      # :call-seq:
      #   self.d1 = value
      #
      # Sets the first diagonal parameter.

      ##
      # :method: d2
      # :call-seq:
      #   d2 -> Float
      #
      # Returns the second diagonal parameter.

      ##
      # :method: d2=
      # :call-seq:
      #   self.d2 = value
      #
      # Sets the second diagonal parameter.

      ##
      # :method: x1
      # :call-seq:
      #   x1 -> Float
      #
      # Returns the first coordinate.

      ##
      # :method: x1=
      # :call-seq:
      #   self.x1 = value
      #
      # Sets the first coordinate.

      ##
      # :method: y1
      # :call-seq:
      #   y1 -> Float
      #
      # Returns the second coordinate.

      ##
      # :method: y1=
      # :call-seq:
      #   self.y1 = value
      #
      # Sets the second coordinate.

      ##
      # :method: param
      # :call-seq:
      #   param -> Array
      #
      # Returns the five BLAS rotation parameters, including the flag.

      ##
      # :method: to_a
      # :call-seq:
      #   to_a -> Array
      #
      # Returns <tt>[d1, d2, x1, y1, param]</tt> .

      ##
      # :method: to_s
      # :call-seq:
      #   to_s -> String
      #
      # Formats the modified rotation parameters for display.
    end

    # Double-precision modified real plane rotation parameters for
    # RAtlas::Blas#rotm.
    class Drotmg < Rotg
      ##
      # :singleton-method: new
      # :call-seq:
      #   new(d1, d2, x1, y1) -> Drotmg
      #
      # Computes modified rotation parameters from four real arguments.

      ##
      # :method: d1
      # :call-seq:
      #   d1 -> Float
      #
      # Returns the first diagonal parameter.

      ##
      # :method: d1=
      # :call-seq:
      #   self.d1 = value
      #
      # Sets the first diagonal parameter.

      ##
      # :method: d2
      # :call-seq:
      #   d2 -> Float
      #
      # Returns the second diagonal parameter.

      ##
      # :method: d2=
      # :call-seq:
      #   self.d2 = value
      #
      # Sets the second diagonal parameter.

      ##
      # :method: x1
      # :call-seq:
      #   x1 -> Float
      #
      # Returns the first coordinate.

      ##
      # :method: x1=
      # :call-seq:
      #   self.x1 = value
      #
      # Sets the first coordinate.

      ##
      # :method: y1
      # :call-seq:
      #   y1 -> Float
      #
      # Returns the second coordinate.

      ##
      # :method: y1=
      # :call-seq:
      #   self.y1 = value
      #
      # Sets the second coordinate.

      ##
      # :method: param
      # :call-seq:
      #   param -> Array
      #
      # Returns the five BLAS rotation parameters, including the flag.

      ##
      # :method: to_a
      # :call-seq:
      #   to_a -> Array
      #
      # Returns <tt>[d1, d2, x1, y1, param]</tt> .

      ##
      # :method: to_s
      # :call-seq:
      #   to_s -> String
      #
      # Formats the modified rotation parameters for display.
    end

  end
end
