require_relative '../testblas'

class TestEmptyMatrixConstructor < TestBlas
  def test_empty_matrix_constructors
    [
      [SingleBlas[], [0, 0], []],
      [SingleBlas[[]], [1, 0], [[]]],
      [SingleBlas[nil], [0, 0], []]
    ].each do |matrix, shape, values|
      assert_instance_of SingleBlas, matrix
      assert_equal shape, [matrix.nrows, matrix.ncols]
      assert_equal values, matrix.to_a
    end
  end
end
