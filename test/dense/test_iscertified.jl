# The flag of the two result types that moved from BallArithmetic: BallArithmetic's `iscertified`
# reads it, and the spelling it had in BallArithmetic 0.3.0 still resolves with a deprecation
# warning (src/CertifiedPseudospectra.jl). Taken from BallArithmetic's test/test_iscertified.jl.

using Test
using BallArithmetic
using CertifiedPseudospectra
using CertifiedPseudospectra: sylvester_resolvent_precompute, parametric_resolvent_bound,
                             SylvesterResolventResult, ParametricResolventResult
using LinearAlgebra
using Random

@testset "iscertified and the 0.3.0 flag names of the moved result types" begin
    rng = MersenneTwister(20261107)
    Tu = Matrix(UpperTriangular(0.3 * randn(rng, ComplexF64, 8, 8))) + Diagonal(ComplexF64.(1:8))
    syl = sylvester_resolvent_precompute(Tu, 3)
    par = parametric_resolvent_bound(syl, Tu, 0.5 + 0.0im)
    @test syl isa SylvesterResolventResult
    @test par isa ParametricResolventResult

    for (r, old) in ((syl, :precomputation_success), (par, :success))
        @test iscertified(r) isa Bool
        @test iscertified(r) === getfield(r, :certified)
        @test @inferred(iscertified(r)) === r.certified
        @test getproperty(r, old) === getfield(r, :certified)
        # `Base.depwarn` prints under `--depwarn=yes`, which `Pkg.test` sets
        if Base.JLOptions().depwarn == 1
            @test_deprecated getproperty(r, old)
        end
        @test !(old in propertynames(r))
        @test old in propertynames(r, true)
        @test :certified in propertynames(r)
        @test propertynames(r) == fieldnames(typeof(r))
    end
end
