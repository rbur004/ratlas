require_relative '../testblas'

class TestVectorLength < TestBlas
  def test_length_is_the_euclidean_norm
    assert_in_delta 5, SingleBlas[3, 4].length, @flteps
  end
end
