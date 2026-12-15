require_relative '../testblas'

class TestBlasOperators < TestBlas
  def test_vector_operators_for_blas_and_lapack
    [SingleBlas, DoubleBlas, DoubleLapack].each do |type|
      a = type[10, 12, 16]
      b = type[5, 6, 3]

      assert_equal [15, 18, 19], (a + b).to_a
      assert_equal [15, 18, 19], a.axpy(b).to_a
      assert_equal [5, 6, 13], (a - b).to_a
      assert_equal 170, a * b
      assert_equal [10, 12, 16], a.to_a
      assert_equal [5, 6, 3], b.to_a
    end
  end
end
