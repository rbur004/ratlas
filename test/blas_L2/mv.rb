require_relative '../testblas'

class TestBlasMatrixVector < TestBlas
  def test_matrix_vector_multiplication
    matrix = DoubleBlas[[1, 2, 3], [4, 5, 6]]
    x = DoubleBlas[7, 8, 9]

    result = matrix.mv(x)

    assert_instance_of DoubleBlas, result
    refute_same matrix, result
    assert_equal [2, 1], [result.nrows, result.ncols]
    assert_equal [50, 122], result.to_a
    assert_equal [[1, 2, 3], [4, 5, 6]], matrix.to_a
    assert_equal [7, 8, 9], x.to_a
  end

  def test_multiplication_on_a_duplicate_matrix
    matrix = DoubleBlas[[1, 2], [3, 4]]

    assert_equal [5, 11], matrix.dup.mv(DoubleBlas[1, 2]).to_a
  end

  def test_transpose_of_row_major_matrix
    matrix = Blas.new(2, 3, Blas::S, Blas::GE, Blas::RowMajor)
    [[1, 2, 3], [4, 5, 6]].each_with_index do |row, i|
      row.each_with_index { |value, j| matrix[i, j] = value }
    end

    assert_equal [39, 54, 69], matrix.mv([Blas::Trans], nil, SingleBlas[7, 8]).to_a
  end

  def test_scaling_and_signed_strides_preserve_the_input_buffers
    matrix = DoubleBlas[[1, 2, 3], [4, 5, 6]]
    x = DoubleBlas[3, 111, 2, 222, 1]
    y = DoubleLapack[20, 999, 10]

    result = matrix.mv(nil, 2, x, -2, 3, y, -2)

    assert_instance_of DoubleLapack, result
    assert_equal [124, 999, 58], result.to_a
    assert_equal [3, 111, 2, 222, 1], x.to_a
    assert_equal [20, 999, 10], y.to_a
  end

  def test_strided_result_without_a_supplied_output
    matrix = DoubleBlas[[1, 2, 3], [4, 5, 6]]

    assert_equal [14, 0, 32], matrix.mv([], nil, DoubleBlas[1, 2, 3], 1, nil, nil, 2).to_a
  end

  def test_complex_conjugate_transpose_and_scaling
    i = Complex(0, 1)
    [ComplexBlas, DoubleComplexBlas].each do |type|
      matrix = type[[1 + i, 2, i], [3, 4 - i, 2]]
      result = matrix.mv([Blas::ConjTrans], i, type[1, i], 1, i, type[1, 2, 3])

      assert_instance_of type, result
      assert_equal [-2 + 2 * i, -4 + 3 * i, -1 + 3 * i], result.to_a
      assert_equal [2 + 4 * i, 2 + 8 * i, 2 * i],
                   matrix.mv([Blas::ConjTrans], 2, type[1, i]).to_a
    end
  end

  def test_empty_matrix_product
    assert_equal [], DoubleBlas[].mv(DoubleBlas[]).to_a
    assert_equal [0, 0], DoubleBlas.new(2, 0).mv(DoubleBlas[]).to_a
  end

  def test_invalid_arguments_raise_before_calling_blas
    matrix = DoubleBlas[[1, 2, 3], [4, 5, 6]]
    x = DoubleBlas[1, 2, 3]

    assert_raises(ArgumentError) { matrix.mv(DoubleBlas[1, 2]) }
    assert_raises(ArgumentError) { matrix.mv(DoubleBlas[[1, 2], [3, 4]]) }
    assert_raises(ArgumentError) { matrix.mv(nil, 1, x, 2) }
    assert_raises(ArgumentError) { matrix.mv(nil, 1, x, 0) }
    assert_raises(ArgumentError) { matrix.mv(nil, 1, x, 1, 1, DoubleBlas[1]) }
    assert_raises(ArgumentError) { matrix.mv([Blas::Upper], 1, x) }
    assert_raises(TypeError) { matrix.mv(SingleBlas[1, 2, 3]) }
    assert_raises(TypeError) { IntegerBlas[[1, 2], [3, 4]].mv(IntegerBlas[1, 2]) }
    assert_raises(ArgumentError) { Blas.new(2, 3, Blas::D, Blas::GB).mv(x) }
  end
end
