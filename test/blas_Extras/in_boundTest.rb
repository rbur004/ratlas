require_relative '../testblas'

class TestBlasWithinBound < TestBlas
  def test_real_tolerance_is_inclusive
    a = SingleBlas[1, 2, 7, -8, -5, -10, -9, 10, 6]
    b = SingleBlas[1, 2, 7, -7, -5, -10, -9, 10, 6]

    assert a.within_bound(b, 1)
    refute a.within_bound(b, 0.5)
    refute a.within_bound(SingleBlas[1], 1)
  end

  def test_complex_tolerance_uses_magnitude
    a = ComplexBlas[Complex(1, 2), Complex(7, -8), Complex(-5, -10), Complex(-9, 10)]
    b = ComplexBlas[Complex(1, 2), Complex(7, -7), Complex(-5, -10), Complex(-9, 10)]

    assert_equal [0, Complex(0, -1), 0, 0], (a - b).to_a
    assert a.within_bound(b, 1)
    refute a.within_bound(b, 0.5)
  end
end
