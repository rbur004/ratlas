require_relative '../testblas'

class TestComplexBlas < TestBlas
  def test_complex_vector_storage_and_rows
    values = [Complex(1, 2), Complex(7, -8), Complex(-5, -10), Complex(-9, 10)]
    vector = ComplexBlas[*values]

    assert_equal Blas::C, vector.data_type
    assert_equal 8, vector.data_size
    assert_equal [4, 1], [vector.nrows, vector.ncols]
    assert_equal values, vector.to_a

    rows = []
    vector.each_row { |row, index| rows << [index, row.to_a] }
    assert_equal values.each_with_index.map { |value, index| [index, [value]] }, rows
  end

  def test_complex_vector_format_with_large_exponents
    vector = DoubleComplexBlas[Complex(1e100, -1e100)]

    assert_equal '[ 1.000000E+100 - i1.000000E+100]', vector.to_s
  end
end
