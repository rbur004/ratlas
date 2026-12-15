require_relative '../testblas'

class TestBlasEquality < TestBlas
  def test_equal_vectors_compare_by_value
    values = [1, 2, 7, -8, -5, -10, -9, 10, 6]
    assert_equal SingleBlas[*values], SingleBlas[*values]
    assert_equal SingleBlas[1], SingleBlas[1]
  end

  def test_vectors_with_different_values_or_shapes_compare_unequal
    refute_equal SingleBlas[1], SingleBlas[2]
    refute_equal SingleBlas[1], SingleBlas[1, 2]
  end
end
