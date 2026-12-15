require_relative '../testblas'

class TestBlasAbs < TestBlas
  def test_elementwise_absolute_value
    matrix = SingleBlas[[-1, 2, 3], [4, -5, 6], [7, 8, -9]]

    assert_equal [[1, 2, 3], [4, 5, 6], [7, 8, 9]], matrix.abs.to_a
    assert_equal(-1, matrix[0, 0])
  end
end
