require_relative '../testblas'

class TestMatrixIndexing < TestBlas
  def test_vector_index_read_and_write
    [SingleBlas, SingleLapack].each do |type|
      vector = type[1, 2, 3, 4, 5]
      assert_equal 2, vector[1]
      vector[2] = 8
      assert_equal [1, 2, 8, 4, 5], vector.to_a
    end
  end
end
