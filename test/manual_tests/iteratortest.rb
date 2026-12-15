require_relative '../testblas'

class TestBlasIterators < TestBlas
  def test_row_and_column_traversal_of_a_matrix
    values = [[10, 20, 30], [40, 50, 60], [70, 80, 90]]
    check_traversal(IntegerBlas[*values], values)
  end

  def test_row_and_column_traversal_of_a_vector
    check_traversal(IntegerBlas[12, 10, 8], [[12], [10], [8]])
  end

  private

  def check_traversal(matrix, rows)
    row_values = []
    matrix.each { |value| row_values << value }
    assert_equal rows.flatten, row_values

    rows_by_index = []
    matrix.each_by_row_with_index { |value, row, col| rows_by_index << [value, row, col] }
    expected = rows.each_with_index.flat_map do |row, r|
      row.each_with_index.map { |value, c| [value, r, c] }
    end
    assert_equal expected, rows_by_index

    row_vectors = []
    matrix.each_row { |row, index| row_vectors << [index, row.to_a] }
    assert_equal rows.each_with_index.map { |row, index| [index, row] }, row_vectors

    columns = rows.transpose
    column_values = []
    matrix.each_by_col { |value| column_values << value }
    assert_equal columns.flatten, column_values

    cols_by_index = []
    matrix.each_by_col_with_index { |value, row, col| cols_by_index << [value, row, col] }
    expected = columns.each_with_index.flat_map do |col, c|
      col.each_with_index.map { |value, r| [value, r, c] }
    end
    assert_equal expected, cols_by_index

    column_vectors = []
    matrix.each_col { |col, index| column_vectors << [index, col.to_a] }
    assert_equal columns.each_with_index.map { |col, index| [index, col] }, column_vectors
  end
end
