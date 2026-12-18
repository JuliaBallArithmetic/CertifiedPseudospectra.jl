# check_circle_direct with dense_sigma_min_lo: the cover of rem:cover on σ_min(A − zI) itself. On a
# normal matrix σ_min(A − zI) = min_i |λ_i − z|, so the certified floor is checked against the
# distance from the circle to the spectrum; on a non-normal one against an a priori lower bound
# and the dense σ_min at 512 points of the circle; a circle through an eigenvalue at a sample point fails at that point.
using Test, LinearAlgebra, Random, CertifiedPseudospectra, BallArithmetic

@testset "check_circle_direct: the direct dense cover" begin
    λ = [0.2, -0.3 + 0.1im, 0.1im, 2.0, -1.5 - 1.0im]
    Q = Matrix(qr(randn(MersenneTwister(1), ComplexF64, 5, 5)).Q)
    A = Q * Diagonal(λ) * Q'
    bA = BallMatrix(A)
    for R in (0.7, 1.2)
        chk = check_circle_direct(z -> dense_sigma_min_lo(bA, z), 0.0, R; maxdepth = 64)
        @test chk.ok && chk.region_ok && chk.reason === :complete
        dist = minimum(abs(abs(l) - R) for l in λ)
        @test 0 < chk.floor <= dist
        @test chk.floor >= 0.5 * dist
        @test chk.minσ11 == chk.floor
    end
    # a non-normal matrix, 0.5I plus a shift of norm 0.3: σ_min(B − zI) ≥ |z − 0.5| − 0.3 ≥ 0.2 on |z| = 1
    B = 0.5I + 0.3 * diagm(1 => ones(29))
    bB = BallMatrix(Matrix(B))
    chk = check_circle_direct(z -> dense_sigma_min_lo(bB, z), 0.0, 1.0; maxdepth = 64)
    dense = minimum(minimum(svdvals(B - cis(2π * k / 512) * I)) for k in 0:511)
    @test chk.ok && 0.2 * 0.5 <= chk.floor <= dense
    # an eigenvalue at the sample z = R (angle 0): the point itself fails
    D = BallMatrix(Matrix(Diagonal([1.0, 0.25, -3.0])))
    chk = check_circle_direct(z -> dense_sigma_min_lo(D, z), 0.0, 1.0)
    @test !chk.ok && chk.reason === :point_fails && chk.floor == 0
end
