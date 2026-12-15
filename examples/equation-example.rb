$LOAD_PATH.unshift(File.expand_path('../ruby_extension', __dir__))
require 'ratlas'

include RAtlas

puts 'A matrix built from columns'
puts SingleBlas.columns([3.6, 4.5], [1.2, 1.3])

puts 'A complex matrix'
puts ComplexBlas[[Complex(3.6, 2.8), Complex(4.5, -8.2)],
                 [Complex(1.2, 4.4), Complex(1.3, 9.1)]]

matrix = DoubleLapack[[2, 3], [4, 1]]
rhs = DoubleLapack[8, 6]
pivots = IntegerBlas.new(matrix.nrows)
solution = matrix.xgesv(rhs, pivots)
puts "Solution: #{solution.to_a.inspect}"
