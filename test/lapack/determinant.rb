require_relative '../testblas'

class TestLapackDeterminant < TestBlas
  def test_determinant_preserves_the_input
    entries = [[1, 2, 3], [0, 1, 4], [1, 2, 1]]
    matrix = DoubleLapack[*entries]

    assert_in_delta(-2, matrix.determinant, @dbleps)
    assert_equal entries, matrix.to_a
  end

  def test_determinant_after_lu_factorization
    matrix = DoubleLapack[[1, 2, 3], [0, 1, 4], [1, 2, 1]]
    matrix.xgetrf!(IntegerBlas.new(3))

    assert_in_delta(-2, matrix.determinant, @dbleps)
  end

  def test_singular_matrix_has_zero_determinant
    matrix = DoubleLapack[[1, 2, 3], [1, 2, 3], [1, 2, 1]]

    assert_equal 0, matrix.determinant
  end
end
