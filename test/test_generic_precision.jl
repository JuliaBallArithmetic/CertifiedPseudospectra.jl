# A stored ball matrix of another precision (BigFloat): the frame quantities by ball products in
# that precision, the far block supplied by the caller (`far_bound`), and the floors, counts and
# discs of §2 from them. The far block is bounded here by one rigorous SVD of (I − QQ*)A(I − QQ*),
# which bounds ‖G22‖ = ‖P⊥AP⊥‖ since P⊥ = P⊥(I − QQ*) = (I − QQ*)P⊥ and ‖P⊥‖ ≤ 1.

@testset "generic precision: BigFloat ball matrix" begin
    setprecision(BigFloat, 256) do
        n = 60
        A = diagm(0 => big(0.5) .^ (0:(n - 1)), 1 => fill(big(0.1), n - 1))
        Ab = BallMatrix(A)
        A64 = Float64.(A)
        R = 0.375
        Q, _ = two_sided_frame(x -> A64 * x, x -> A64' * x, n, R; ks = 10)
        Qb = BallMatrix(Matrix{BigFloat}(Q))
        Pb = BallMatrix(Matrix{BigFloat}(I, n, n)) - Qb * Qb'
        gbar = svd_bound_L2_opnorm(Pb * Ab * Pb)
        abar = svd_bound_L2_opnorm(Ab)
        sc = certify_split(LinOp(Ab), Q; far_bound = (gbar, abar))
        @test eltype(mid(sc.G)) <: Union{BigFloat, Complex{BigFloat}}
        @test sc.gbar >= gbar && sc.gbar < R
        @test 0 <= sc.α < 1

        # floor at a point against the true smallest singular value (computed in BigFloat)
        for z in (0.7, 0.45 + 0.1im, -0.6)
            f = resolvent_floor(sc, z)
            @test f.ok
            @test f.floor <= Float64(minimum(svdvals(Matrix{Complex{BigFloat}}(A) - z * I)))
        end
        # the two eigenvalues 1 and 1/2 outside |z| = R
        ext = certify_exterior(sc, R)
        @test ext.ok && ext.count == 2

        # the same frame in Float64 certifies no smaller couplings than the BigFloat one
        sc64 = certify_split(A64, Q; target = R)
        @test sc.γ1 <= sc64.γ1 && sc.γ2 <= sc64.γ2

        # circles with a BigFloat centre and radius: the eigenvalue 1/2 in a disc of radius 1e-6,
        # and a disc of radius 1e-5 at distance 5e-5 from it, with none. (With this Float64 frame
        # γ1γ2 ≈ 2e-7, so the hypothesis fails below a radius of about 1e-8.)
        c1, okc1, ck1 = count_disc(sc, big(0.5) + 0im, big(1e-6))
        @test okc1 && c1 == 1 && ck1.center isa Complex{BigFloat}
        c0, okc0, _ = count_disc(sc, big(0.5) + big(5e-5) + 0im, big(1e-5))
        @test okc0 && c0 == 0

        # a complex ball matrix with a real frame: the frame is carried in the complex type
        Abc = BallMatrix(Complex{BigFloat}.(A), rad(Ab))
        scc = certify_split(LinOp(Abc), Q; far_bound = (gbar, abar))
        @test certify_exterior(scc, R).count == 2
    end
end

# The frame itself in BigFloat: the Golub-Kahan-Lanczos recurrence, its start vector and its bidiagonal
# are kept in the working precision and it stops at that unit roundoff, so on singular values
# 2^-(i-1) it reaches i = 71 (about 8e-22) with Ritz values correct to the roundoff of σ₁, where
# the Float64 recurrence stops near 1e-14. With both sides spanned, ‖P⊥AP⊥‖ ≤ σ_{ks+1} (prop:frame).
@testset "generic precision: BigFloat frame" begin
    setprecision(BigFloat, 256) do
        n = 160
        rng = Random.MersenneTwister(7)
        U = Matrix(qr(big.(randn(rng, n, n))).Q)      # orthogonal to the BigFloat roundoff
        V = Matrix(qr(big.(randn(rng, n, n))).Q)
        s = big(2.0) .^ -(0:(n - 1))
        A = U * Diagonal(s) * V'
        ks = 70
        Q, info = two_sided_frame(x -> A * x, x -> A' * x, n, big(2.0)^-75; ks, keig = false,
            T = BigFloat)
        @test eltype(Q) == BigFloat && eltype(info.ritz_sv) == BigFloat
        @test info.dimQ == 2ks
        @test maximum(abs.(info.ritz_sv[1:ks] .- s[1:ks])) <= big(2.0)^-230   # roundoff of σ₁ = 1
        @test norm(Q' * Q - I) <= big(2.0)^-200
        P = I - Q * Q'
        @test opnorm(P * A * P) <= s[ks + 1] * (1 + big(2.0)^-100)
        # the Float64 recurrence stops near its own roundoff
        A64 = Float64.(A)
        _, info64 = two_sided_frame(x -> A64 * x, x -> A64' * x, n, 1e-20; ks, keig = false)
        @test minimum(info64.ritz_sv) > 1e-15
    end
end

# compression = :schur: the eigenvalues of the compression counted through the diagonal of a Schur
# pair of its midpoint, with ‖ZTZ⁻¹ − mid(G)‖ added to the homotopy bound. On eigenvalues 10^-(2k),
# k = 0..19 and below, at 256 bits: the eleven of modulus > 1e-21 outside |z| = 1e-21.
@testset "generic precision: Schur count of the compression" begin
    setprecision(BigFloat, 256) do
        rng = Random.MersenneTwister(13)
        n = 60
        λ = vcat(big(10.0) .^ -(0:2:38), big(10.0) .^ -(40:(40 + n - 21)))
        V = Matrix(qr(big.(randn(rng, n, n))).Q) + big(0.1) * big.(randn(rng, n, n))
        A = V * Diagonal(λ) / V
        Ab = BallMatrix(A)
        R = big(1e-21)
        Q, _ = two_sided_frame(x -> A * x, x -> A' * x, n, R; ks = 16, T = BigFloat)
        Qb = BallMatrix(Matrix{BigFloat}(Q))
        Pb = BallMatrix(Matrix{BigFloat}(I, n, n)) - Qb * Qb'
        gbar = svd_bound_L2_opnorm(Pb * Ab * Pb)
        abar = svd_bound_L2_opnorm(Ab)
        @test gbar < R
        sc = certify_split(LinOp(Ab), Q; far_bound = (gbar, abar), compression = :schur)
        @test sc.comp isa SchurCount && sc.comp.etaS < 1e-60
        cnt, ok, chk = count_exterior(sc, R)
        @test ok && cnt == count(>(R), λ) == 11
        @test chk.minσ11 > sc.etaG
        # a disc about the eigenvalue 1e-10 holding it alone
        c1, ok1, _ = count_disc(sc, big(1e-10) + 0im, big(1e-11))
        @test ok1 && c1 == 1
    end
end
