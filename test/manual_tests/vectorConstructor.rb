require_relative '../testblas'

class TestVectorConstructor < TestBlas
  def test_brackets_create_a_column_vector
    vector = SingleBlas[1, 2, 3, 4]

    assert_equal [4, 1], [vector.nrows, vector.ncols]
    assert_equal [1, 2, 3, 4], vector.to_a
  end
end
