require 'minitest/autorun'
$LOAD_PATH.unshift(File.expand_path('../ruby_extension', __dir__))
require 'ratlas'

class TestBlas < Minitest::Test
  include RAtlas
  include Math

  def setup
    @flteps = 1e-4
    @dbleps = 1e-6
  end

  private

  def assert_close(message, actual, expected, tolerance)
    if expected.is_a?(Blas)
      assert_kind_of Blas, actual, message
      assert_equal [expected.nrows, expected.ncols], [actual.nrows, actual.ncols], message
      actual.to_a.flatten.zip(expected.to_a.flatten).each_with_index do |(value, reference), index|
        assert_close("#{message}, element #{index}", value, reference, tolerance)
      end
    elsif tolerance.is_a?(Complex)
      assert_in_delta expected.real, actual.real, tolerance.real, message
      assert_in_delta expected.imag, actual.imag, tolerance.imag, message
    else
      assert_operator (actual - expected).abs, :<=, tolerance,
                      "#{message}: expected #{expected.inspect} within #{tolerance}, got #{actual.inspect}"
    end
  end
end
