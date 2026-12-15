require_relative '../testblas'

class TestBlasOrdering < TestBlas
  def test_vectors_have_no_ordering_operators
    vector = SingleBlas[1, 2, 7, -8, -5, -10, -9, 10, 6]

    refute_respond_to vector, :<
    refute_respond_to vector, :<=
  end
end
