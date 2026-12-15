Ratlas is a Ruby extension for BLAS and LAPACK. On Fedora it builds against ATLAS or FlexiBLAS with 32-bit BLAS integers.

See the Atlas FAQ for details. http://math-atlas.sourceforge.net/faq.html

Atlas is released under a modified BSD license. To be compatible, this code is released under the same terms and condition as Atlas. 

Conventions:

Blas and Lapack are Fortran libraries. Atlas provides a C calling layer, which also allows both row and column ordered matrices. The library function's naming convention uses the first letter to indicate the data type the call uses.
    i.e. S - Real (or float), D - Double, C - Complex (float), Z - Double Complex.
         SDS - Real Source and Result, but use Double's in calculations.

The next two letters indicate the Matrix type.
    i.e.    GE-General,     GB - General Banded
            HE-Hermitian,   HB - Hermitian Banded,  HP - Hermitian Packed
            SY-Symmetric,   SB - Symmetric Banded,  SP - Symmetric Packed
            TR-Triangular,  TB - Triangular Banded, TP - Triangular Packed

In this Ruby implementation, these two prefixes are not included in the name. The C library function called is determined by the Ruby object. e.g. The level one cblas library has functions cblas_saxpy(...), cblas_daxpy(...), cblas_caxpy(...) and cblas_zaxpy(...). The Ruby library only has a single method call, axpy(...). 

The cblas library also requires a number of arguments to be passed to calls to specify the matrix dimensions and layout. The Ruby calls reorder the arguments so that the common default values can be determined from inspection  of the matrix objects and only need to be included in the argument list if they are being overridden. 

The Ruby matrix object is stored in a C data structure exposed in Ruby as a family of Blas objects. The elements are only translated into Ruby numeric objects if they are directly accessed from the Ruby code. This includes a field to store the last scalar result so it may be used in the next call without having to go through a translation process. 

Complex numbers are stored as pairs of floats, and double complex numbers as pairs of doubles immediately adjacent in memory. This is the format used in cblas. When accessed in Ruby, both types become Ruby Complex objects.

A vector is stored as a one-column matrix.

The Blas class provides shared matrix and vector operations. SingleBlas,
DoubleBlas, ComplexBlas, DoubleComplexBlas, and IntegerBlas provide typed
constructors. The Lapack class extends Blas with factorization and solve
methods. Its typed subclasses are SingleLapack and DoubleLapack.


Building on Fedora:

Install the development packages for ATLAS:

    sudo dnf install gcc make ruby-devel pkgconf-pkg-config atlas-devel

From the repository root:

    cd ruby_extension
    ruby extconf.rb
    make
    ruby -I. -r ratlas -e 'puts RAtlas::DoubleBlas[1, 2].to_a.inspect'

To build with FlexiBLAS, install flexiblas-devel in place of atlas-devel.
Run `ruby extconf.rb --with-blas=flexiblas` before `make` to select it
explicitly. The extension uses the 32-bit BLAS integer interface. With
both packages present, configuration defaults to ATLAS. To use ATLAS
through FlexiBLAS, install flexiblas-atlas and set FLEXIBLAS=ATLAS when
running Ruby.

Run `make install` to install the extension for the configured Ruby.

Gem installation

RubyGems builds the native extension using the Fedora development packages above.

    gem install --local pkg/ratlas-0.1.0.gem

To select FlexiBLAS, pass `-- --with-blas=flexiblas` to the install command.
See README.rdoc for the gem build command.

API documentation

See README.rdoc for the guide. Generate the HTML reference from the repository
root with `rdoc --op doc/rdoc`, then open doc/rdoc/index.html.

Testing

Install Minitest and the Matrix gem for the same Ruby used to build Ratlas
if either gem is missing.

    gem install minitest matrix

From the repository root, run the full suite, including the examples.

    make -C ruby_extension
    ruby test/test_run_all.rb

Run an individual test file, only the example tests, or the entire suite
with test names.

    ruby test/blas_L1/dot.rb
    ruby test/examples/examples.rb
    ruby test/test_run_all.rb --verbose

The suite includes numerical fixtures from GSL and IBM, matrix and vector
checks, and runnable examples. Run the BLAS Level 2 matrix-vector tests
with this command.

    ruby test/blas_L2/mv.rb

Matrix-vector multiplication

For general dense real or complex matrices, `a.mv(x)` returns a new column
vector containing A * x. The full form is
`a.mv(options, alpha, x, incx = 1, beta = 0, y = nil, incy = 1)` and computes
alpha * op(A) * x + beta * y. Pass nil or [Blas::NoTrans] for A,
[Blas::Trans] for its transpose, or [Blas::ConjTrans] for its conjugate
transpose. A nil alpha uses 1. All vectors must have the matrix's data type.

The result uses the supplied y as its initial contents. If y is omitted,
the result starts with zeros. Nonzero signed increments select the vector
positions to read or update. The returned vector retains padding and any
unused values from y.

Running the examples

From the repository root, run a script directly after building Ratlas.

    ruby examples/equation-example.rb
    ruby examples/simultaneous.rb
    ruby examples/truss/truss_3.rb

The simultaneous-equation comparison uses Ruby's Matrix gem. The
truss_rachel_3.rb example reports that the supplied 3D model produces a
singular system with no unique solution.




