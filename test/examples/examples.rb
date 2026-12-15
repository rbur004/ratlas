require 'open3'
require 'rbconfig'
require 'tmpdir'
require_relative '../testblas'
require_relative '../../examples/truss'

class TestRatlasExamples < TestBlas
  EXAMPLES_DIR = File.expand_path('../../examples', __dir__)
  TRUSS_MEMBERS = {
    'truss_1' => 20,
    'truss_2' => 18,
    'truss_3' => 12,
    'truss_4' => 12,
    'truss_5' => 10,
    'truss_rachel_1' => 56,
    'truss_rachel_2' => 52
  }.freeze

  def test_equation_example
    output = run_example('equation-example.rb')

    assert_includes output, 'A complex matrix'
    solution = output.lines.find { |line| line.start_with?('Solution:') }
    refute_nil solution
    x, y = solution.delete_prefix('Solution:').delete('[]').split(',').map { |value| Float(value) }
    assert_in_delta 1, x, @dbleps
    assert_in_delta 2, y, @dbleps
  end

  def test_ruby_matrix_example
    forces = reported_forces(run_example('simultaneous.rb'))

    assert_equal 9, forces.size
    assert_in_delta(-4, forces.fetch('BF'), @dbleps)
    assert_in_delta 9, forces.fetch('EF'), @dbleps
  end

  TRUSS_MEMBERS.each do |name, count|
    define_method("test_#{name}_reports_member_forces") do
      forces = reported_forces(run_example("truss/#{name}.rb"))

      assert_equal count, forces.size
      assert forces.values.all?(&:finite?), "#{name} returned a nonfinite force"
    end
  end

  def test_truss_3_reference_forces
    forces = reported_forces(run_example('truss/truss_3.rb'))

    assert_in_delta(-4.12, forces.fetch('BC'), 0.01)
    assert_in_delta 0.901, forces.fetch('BE'), 0.001
    assert_in_delta 3.38, forces.fetch('FE'), 0.01
  end

  def test_rachel_box_truss_reports_singular_input
    output = run_example('truss/truss_rachel_3.rb')

    assert_includes output, 'singular equilibrium matrix and no unique solution'
    assert_empty reported_forces(output)
  end

  def test_shared_truss_solver_balances_each_joint
    truss = Truss.new(
      [['A', [0, 0], [0, 0]], ['B', [2, 0], [0, -6]], ['C', [0, 2], [0, 0]]],
      [['AB', ['A', 'B']], ['AC', ['A', 'C']], ['BC', ['B', 'C']],
       ['Ax', ['A', 'Fx']], ['Ay', ['A', 'Fy']], ['Cx', ['C', 'Fx']]]
    )

    assert_equal [3, 3, -3, -6, -6, 6], truss.solve.to_a
    assert_equal truss.force_vector.to_a, truss.calculated_loads
  end

  private

  def run_example(path)
    stdout, stderr, status = Open3.capture3(
      RbConfig.ruby, File.join(EXAMPLES_DIR, path), chdir: Dir.tmpdir
    )
    assert status.success?, "#{path} failed (#{status}): #{stderr}"
    assert_empty stderr, path
    stdout
  end

  def reported_forces(output)
    output.lines.grep(/\AMember /).to_h do |line|
      name = line.split.fetch(1).delete_suffix(',')
      force = Float(line.split('force = ').fetch(1))
      [name, force]
    end
  end
end
