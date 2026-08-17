using Test
@testset "Input precision is preserved" begin
    using FixedPointAcceleration

    # A simple contraction with fixed point 2 in every coordinate.
    contraction(x) = x ./ 2 .+ 1

    @testset "Float32 vector input stays Float32 ($algorithm)" for algorithm in (:Simple, :Anderson)
        starting_point = Float32[0.5, 3.0, 10.0]
        fp = fixed_point(contraction, starting_point; Algorithm = algorithm,
                         ConvergenceMetricThreshold = 1e-6)
        @test fp.TerminationCondition_ == :ReachedConvergenceThreshold
        @test eltype(fp.Inputs_) == Float32
        @test eltype(fp.Outputs_) == Float32
        @test eltype(fp.FixedPoint_) == Float32
        @test fp.Convergence_ isa Float32
        @test all(isapprox.(fp.FixedPoint_, 2.0f0; atol = 1.0f-5))
    end

    @testset "Float32 scalar input stays Float32 ($algorithm)" for algorithm in (:Simple, :Anderson)
        fp = fixed_point(contraction, 0.5f0; Algorithm = algorithm,
                         ConvergenceMetricThreshold = 1e-6)
        @test fp.TerminationCondition_ == :ReachedConvergenceThreshold
        @test eltype(fp.Inputs_) == Float32
        @test eltype(fp.FixedPoint_) == Float32
        @test isapprox(fp.FixedPoint_[1], 2.0f0; atol = 1.0f-5)
    end

    @testset "Dampening does not promote Float32 iterates" begin
        fp = fixed_point(contraction, Float32[0.5, 3.0, 10.0]; Algorithm = :Simple,
                         Dampening = 0.5, ConvergenceMetricThreshold = 1e-6)
        @test eltype(fp.Inputs_) == Float32
        @test eltype(fp.FixedPoint_) == Float32
    end

    @testset "Integer input still promotes to Float64 ($algorithm)" for algorithm in (:Simple, :Anderson)
        fp_vector = fixed_point(contraction, [1, 3, 10]; Algorithm = algorithm)
        @test eltype(fp_vector.Inputs_) == Float64
        @test eltype(fp_vector.FixedPoint_) == Float64

        fp_scalar = fixed_point(contraction, 1; Algorithm = algorithm)
        @test eltype(fp_scalar.Inputs_) == Float64
        @test eltype(fp_scalar.FixedPoint_) == Float64
    end

    @testset "BigFloat input keeps its own precision" begin
        fp = fixed_point(contraction, BigFloat[0.5, 3.0]; Algorithm = :Simple,
                         ConvergenceMetricThreshold = 1e-30)
        @test eltype(fp.Inputs_) == BigFloat
        @test eltype(fp.FixedPoint_) == BigFloat
    end
end
