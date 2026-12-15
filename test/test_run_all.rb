require_relative 'testblas'

Dir.glob('*/*.rb', base: __dir__).sort.each do |path|
  require_relative path
end
