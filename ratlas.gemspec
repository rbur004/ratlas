# frozen_string_literal: true

Gem::Specification.new do |spec|
  spec.name = 'ratlas'
  spec.version = '0.1.0'
  spec.authors = ['Rob Burrowes']
  spec.homepage = 'https://github.com/rbur004/ratlas'
  spec.summary = 'Ruby matrices and vectors backed by native BLAS and LAPACK'
  spec.description = 'Ratlas provides typed matrices and vectors, BLAS operations, and LAPACK linear solves using ATLAS or FlexiBLAS.'
  spec.license = 'Nonstandard'
  spec.required_ruby_version = '>= 3.1'

  spec.files = %w[
    .document
    .rdoc_options
    History.txt
    README.rdoc
    README.txt
    doc/api.rb
    ratlas.gemspec
    ruby_extension/Makefile
    ruby_extension/extconf.rb
    ruby_extension/rb_atlas.c
  ] + Dir.glob(%w[
    examples/**/*.rb
    test/**/*.rb
    ruby_extension/{blas,lapack,rotg}/include/*.h
    ruby_extension/{blas,lapack,rotg}/src/*/*.c
  ], base: __dir__).sort

  spec.extensions = ['ruby_extension/extconf.rb']
  spec.require_paths = ['lib']
  spec.extra_rdoc_files = %w[README.rdoc History.txt doc/api.rb]
  spec.rdoc_options = ['--main', 'README.rdoc', '--title', 'Ratlas']
  spec.metadata['source_code_uri'] = spec.homepage
end
