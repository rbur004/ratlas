require 'fileutils'
require 'mkmf'

Dir.chdir(__dir__)
build_dir = '.build'
FileUtils.mkdir_p(build_dir)
MakeMakefile::Logging.logfile(File.join(build_dir, 'mkmf.log'))

requested = with_config('blas')
backends = %w[atlas flexiblas]
abort 'Use --with-blas=atlas or --with-blas=flexiblas' if requested && !backends.include?(requested)

backend = (requested ? [requested] : backends).find { |name| pkg_config(name) }
abort 'Install atlas-devel or flexiblas-devel and pkgconf-pkg-config' unless backend

unless have_header('cblas.h') && have_func('cblas_dgemm', 'cblas.h') && have_func('dgetrs_')
  abort "#{backend} is missing the CBLAS or LAPACK interface. See #{build_dir}/mkmf.log"
end

if backend == 'flexiblas'
  unless try_compile(<<~C) && have_func('cblas_daxpby', 'cblas.h')
    #include <cblas.h>
    _Static_assert(sizeof(CBLAS_INT) == sizeof(int), "Ratlas requires 32-bit BLAS integers");
  C
    abort "Ratlas requires the 32-bit integer FlexiBLAS interface. See #{build_dir}/mkmf.log"
  end
  $defs << '-DRATLAS_FLEXIBLAS'
else
  unless have_func('catlas_daxpby', 'cblas.h')
    abort "ATLAS is missing catlas_daxpby. See #{build_dir}/mkmf.log"
  end
end

config = File.join(build_dir, 'conf.mk')
temporary_config = "#{config}.#{Process.pid}"
File.open(temporary_config, 'w') do |file|
  file.puts configuration('.')
  file.puts "DLEXT = #{RbConfig::CONFIG.fetch('DLEXT')}"
  file.puts "LIBPATH = #{libpathflag($DEFLIBPATH | $LIBPATH)}"
  file.puts "LIBS = #{$LIBRUBYARG} #{$libs} #{$LIBS}"
end
File.rename(temporary_config, config)
puts "Configured Ratlas with #{backend}"
