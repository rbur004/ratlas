require_relative '../testblas'

class TestLapackIterators < TestBlas
  def test_vector_values_and_rows
    vector = DoubleLapack[1, 2, 3, 4, 5]
    values = []
    vector.each { |value| values << value }
    assert_equal [1, 2, 3, 4, 5], values
    assert values.all? { |value| value.is_a?(Float) }

    rows = []
    vector.each_row { |row, index| rows << [index, row.to_a] }
    assert_equal [[0, [1]], [1, [2]], [2, [3]], [3, [4]], [4, [5]]], rows
  end
end
