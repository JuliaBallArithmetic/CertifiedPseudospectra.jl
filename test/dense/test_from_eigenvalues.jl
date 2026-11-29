# The testsets of BallArithmetic's test/test_eigenvalues that call the dense pseudospectra code
# (`CertifScripts`, `block_resolvent_floor`, `sigma_min_floor`), copied unchanged with the
# helpers they use; each section names the file and lines it was taken from.
using BallArithmetic
using CertifiedPseudospectra
using CertifiedPseudospectra: block_resolvent_floor, resolvent_bound, sigma_min_floor
using LinearAlgebra
using Random
using Test

# test_spectral_projector_enclosure.jl, lines 9-110 (the whole file's testset)
@testset "Spectral projector and coefficient: enclosure of the projector of A" begin
    Random.seed!(20261011)
    CS = CertifiedPseudospectra.CertifScripts

    function exact_projector(A, inside)            # `inside(λ)` selects the eigenvalues
        setprecision(BigFloat, 512) do
            F = schur(Complex{BigFloat}.(A))
            select = [inside(ComplexF64(λ)) for λ in diag(F.T)]
            k = count(select)
            Z, Tm, _ = ordschur_bigfloat(F.T, F.Z, select)
            n = size(Tm, 1)
            T11, T12, T22 = Tm[1:k, 1:k], Tm[1:k, (k + 1):n], Tm[(k + 1):n, (k + 1):n]
            K = kron(Matrix{Complex{BigFloat}}(I, n - k, n - k), T11) -
                kron(transpose(T22), Matrix{Complex{BigFloat}}(I, k, k))
            Y = reshape(K \ vec(T12), k, n - k)
            PT = [Matrix{Complex{BigFloat}}(I, k, k) Y; zeros(Complex{BigFloat}, n - k, n)]
            Z * PT * Z'
        end
    end
    encloses(B, X) = setprecision(BigFloat, 512) do
        all(abs.(X .- Complex{BigFloat}.(mid(B))) .<= BigFloat.(rad(B)))
    end

    n = 6
    for trial in 1:3
        Ac = Matrix(Diagonal(ComplexF64.([3.0, 3.3, -0.5, 1im, -1im, 0.2 + 0.3im]))) +
             0.15 * randn(ComplexF64, n, n)
        A = BallMatrix(Ac)
        F = schur(Ac)
        centre, radius = 3.15 + 0im, 1.2
        inside(λ) = abs(λ - centre) < radius
        idx = findall(inside, diag(F.T))
        @test length(idx) == 2
        cert = CS.run_certification(Ac, CS.CertificationCircle(centre, radius; samples = 32);
            log_io = devnull)
        P_A = exact_projector(Ac, inside)

        r = compute_spectral_projector_schur(A, idx; resolvent_bound = cert.resolvent_original,
            contour_radius = radius)
        @test isfinite(r.projector_error_bound) && r.projector_error_bound < 1e-9
        @test encloses(r.projector, P_A)
        @test r.orth_defect < 1e-12 && r.fact_defect < 1e-11
        @test istriu(r.schur_form) && r.cluster_indices == 1:2
        @test verify_spectral_projector_properties(r, A; tol = 1e-8, check_commutation = true)

        # without the resolvent bound the result says so
        r0 = compute_spectral_projector_schur(A, idx)
        @test r0.projector_error_bound == Inf
        @test all(rad(r0.projector) .<= rad(r.projector))
        @test_throws ArgumentError compute_spectral_projector_schur(A, idx; resolvent_bound = 1.0)

        # the coefficient: Q₁* P_A v
        v = randn(ComplexF64, n)
        c = compute_spectral_coefficient(A, v, idx; resolvent_bound = cert.resolvent_original,
            contour_radius = radius)
        exact_c = setprecision(BigFloat, 512) do
            Complex{BigFloat}.(c.schur_basis[:, 1:2])' * (P_A * Complex{BigFloat}.(v))
        end
        @test isfinite(c.coefficient_error_bound)
        @test encloses(c.coefficients, exact_c)
        @test compute_spectral_coefficient(A, v, idx).coefficient_error_bound == Inf
        # the projector applied to v agrees with Q₁ c
        Pv = project_vector_spectral(v, r)
        @test encloses(Pv, P_A * Complex{BigFloat}.(v))
    end

    @testset "a ball of matrices" begin
        Ac = Matrix(Diagonal(ComplexF64.([3.0, -0.5, 1im, 0.4]))) + 0.1 * randn(ComplexF64, 4, 4)
        ρ = 1e-7
        A = BallMatrix(Ac, fill(ρ, 4, 4))
        centre, radius = 3.0 + 0im, 1.2
        inside(λ) = abs(λ - centre) < radius
        cert = CS.run_certification(A, CS.CertificationCircle(centre, radius; samples = 32);
            log_io = devnull)
        idx = findall(inside, diag(schur(Ac).T))
        r = compute_spectral_projector_schur(A, idx; resolvent_bound = cert.resolvent_original,
            contour_radius = radius)
        @test isfinite(r.projector_error_bound)
        for _ in 1:20
            Am = Ac + ρ .* rand((-1.0, 1.0), 4, 4)
            @test encloses(r.projector, exact_projector(Am, inside))
        end
    end

    @testset "Hermitian" begin
        H = [4.0 1.0 0.2; 1.0 3.0 0.1; 0.2 0.1 -1.0]
        A = BallMatrix(H)
        λ = eigvals(Hermitian(H))                      # increasing: the cluster is the last two
        centre, radius = (λ[2] + λ[3]) / 2 + 0im, (λ[3] - λ[2]) / 2 + 1.0
        cert = CS.run_certification(complex(H), CS.CertificationCircle(centre, radius; samples = 32);
            log_io = devnull)
        r = compute_spectral_projector_hermitian(A, 2:3; resolvent_bound = cert.resolvent_original,
            contour_radius = radius)
        @test encloses(r.projector, exact_projector(H, z -> abs(z - centre) < radius))
        @test compute_spectral_projector_hermitian(A, 2:3).projector_error_bound == Inf
    end

    @testset "a real matrix with complex eigenvalues is refused in real form" begin
        A = BallMatrix([0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 3.0])
        @test_throws ArgumentError compute_spectral_projector_schur(A, 1:1)
    end
end

# test_ordschur_ball.jl, lines 307-349, inside the file's testset "ordschur_ball"
@testset "ordschur_ball" begin
    @testset "End to end: the bound is above the distance between the two projectors" begin
        # The spectral projector of a triangular matrix for its p-th diagonal entry, v·u with
        # (T − λ)v = 0, u(T − λ) = 0, by substitution.
        function triangular_projector(T, p)
            n = size(T, 1); λ = T[p, p]
            v = zeros(eltype(T), n); v[p] = 1
            for i in (p - 1):-1:1
                v[i] = -sum(T[i, j] * v[j] for j in (i + 1):p) / (T[i, i] - λ)
            end
            u = zeros(eltype(T), n); u[p] = 1
            for j in (p + 1):n
                u[j] = -sum(u[i] * T[i, j] for i in p:(j - 1)) / (T[j, j] - λ)
            end
            return v * transpose(u)
        end
        CS = CertifiedPseudospectra.CertifScripts
        n = 6
        for trial in 1:3
            Ac = Matrix(Diagonal(ComplexF64.([3.0, 0.5, -0.5, 1im, -1im, 0.2 + 0.3im]))) +
                 0.2 * randn(ComplexF64, n, n)
            F = schur(Ac)
            p = argmax(real.(diag(F.T)))                       # the eigenvalue near 3
            select = falses(n); select[p] = true
            ord = ordschur_ball(BallMatrix(F.Z), BallMatrix(F.T), select; A = BallMatrix(Ac))
            radius = 1.0
            cert = CS.run_certification(Ac, CS.CertificationCircle(mid(ord.T)[1, 1], radius;
                samples = 32); log_io = devnull)
            bound = spectral_projector_error_bound(resolvent_bound_A = cert.resolvent_original,
                contour_radius = radius, orth_defect = ord.orth_defect,
                fact_defect = ord.fact_defect)
            distance = setprecision(BigFloat, 512) do
                Fb = schur(Complex{BigFloat}.(Ac))
                pb = argmin(abs.(diag(Fb.T) .- mid(ord.T)[1, 1]))
                P_A = Fb.Z * triangular_projector(Fb.T, pb) * Fb.Z'
                Q = Complex{BigFloat}.(mid(ord.Q))
                P_c = Q * triangular_projector(Complex{BigFloat}.(mid(ord.T)), 1) * Q'
                opnorm(ComplexF64.(P_A - P_c)), opnorm(ComplexF64.(P_A))
            end
            @test isfinite(bound) && bound < 1e-9
            @test bound ≥ distance[1]
            @test distance[2] ≥ 1 - 1e-12                       # a projector, not zero
        end
    end
end

# test_rump_lange_2023.jl, lines 18-23 (the seed and `hermitian`) and 102-133, inside the
# file's testset "Rump-Lange 2023: the Hermitian eigenproblem"
@testset "Rump-Lange 2023: the Hermitian eigenproblem" begin
    rng = MersenneTwister(20261016)
    function hermitian(d, S)
        Q = Matrix(qr(randn(rng, S, length(d), length(d))).Q)
        A = Q * Diagonal(d) * Q'
        return (A + A') / 2
    end
    @testset "through verifyeigall" begin
        A = hermitian([-2.0, -1.0, 0.5, 0.5 + 1e-12, 3.0, 4.0], Float64)
        r = verifyeigall(HermitianBallMatrix(A))
        @test r isa VerifyEigAllResult
        @test r.spectrum_covered && all(r.certified)
        λ = setprecision(() -> eigvals(Hermitian(big.(A))), BigFloat, 1024)
        for (i, v) in enumerate(r.clusters)
            @test count(l -> abs(l - r.centers[i]) <= r.radii[i], λ) == length(v)
            # A Q = Q M on the ball: the residual contains zero
            res = BallMatrix(ComplexF64.(A)) * r.subspaces[i] - r.subspaces[i] * r.blocks[i]
            @test all(abs.(mid(res)) .<= rad(res))
        end
        @test all(l -> any(j -> abs(l - r.gershgorin_centers[j]) <= r.gershgorin_radii[j], 1:6), λ)
        # the pair at distance 1e-12 is separated, into two eigenvectors known to about 1e-3
        @test all(length(v) == 1 for v in r.clusters)
        @test 1e-6 < maximum(rad(r.similarity)) < 1e-1
        # with the threshold it is one cluster with a narrow invariant subspace, and the block
        # resolvent floor of a Hermitian matrix is then the distance to the spectrum
        k = verifyeigall(HermitianBallMatrix(A); kappa = 1e-8)
        @test sort(length.(k.clusters)) == [1, 1, 1, 1, 2]
        @test maximum(rad(k.similarity)) < 1e-12
        f = block_resolvent_floor(k)
        @test f.kappa < 1 + 1e-8
        for z in (0.7 + 0.3im, -5.0 + 0im, 3.5 + 2.0im)
            truth = minimum(svdvals(A - z * I))
            s = sigma_min_floor(f, z; near = true)
            @test 0 < s <= truth * (1 + 1e-10)
            @test s >= 0.99 * truth
        end
        @test_throws MethodError verifyeigall(HermitianBallMatrix(A); maxiter = 3)
        @test_throws ArgumentError BallArithmetic._rumplange2023_eig(BallMatrix(randn(rng, 2, 3)))
    end
end

# test_rump_verifyeigall.jl, lines 77-93 (`_reference_eigvals`, `_sound`) and 445-503
_reference_eigvals(M; bits = 2048) = setprecision(bits) do
    eigvals(Complex{BigFloat}.(M))
end

# Soundness against the reference: every eigenvalue lies in some disc, and each certified disc that
# is disjoint from all the others holds exactly as many eigenvalues as its cluster has members.
function _sound(r, λ)
    c = Complex{BigFloat}.(r.centers)
    ρ = BigFloat.(r.radii)
    all(l -> any(i -> abs(l - c[i]) <= ρ[i], eachindex(c)), λ) || return false
    for i in eachindex(c)
        r.certified[i] || continue
        all(j -> j == i || abs(c[i] - c[j]) > ρ[i] + ρ[j], eachindex(c)) || continue
        count(l -> abs(l - c[i]) <= ρ[i], λ) == length(r.clusters[i]) || return false
    end
    return true
end

@testset "verifyeigall for a pencil with the Rump methods" begin
    rng = MersenneTwister(20261011)
    methods = (:rump2022a, :rump2022adiscclusters, :rump2022aschur, :rump2022aschurstep6)
    cases = [(randn(rng, 8, 8), I + 0.2 * randn(rng, 8, 8)),
        (randn(rng, 12, 12), randn(rng, 12, 12)),
        (randn(rng, ComplexF64, 6, 6), randn(rng, ComplexF64, 6, 6)),
        (Matrix(Diagonal(collect(1.0:6.0))) + triu(randn(rng, 6, 6), 1), Matrix(Diagonal(fill(2.0, 6))))]
    for (A, B) in cases, method in methods
        n = size(A, 1)
        r = verifyeigall(BallMatrix(A), BallMatrix(B); method)
        # the eigenvalues of the pencil at 2048 bits, judged as for one matrix
        λ = setprecision(() -> eigvals(Complex{BigFloat}.(B) \ Complex{BigFloat}.(A)), BigFloat, 2048)
        @test all(isfinite, r.radii)
        @test _sound(r, λ)
        @test !r.spectrum_covered || all(r.certified)
        method === :rump2022a && @test r.spectrum_covered
        # the transformed matrix contains W⁻¹B⁻¹AW
        if maximum(rad(r.similarity)) == 0
            M = setprecision(BigFloat, 512) do
                W = Complex{BigFloat}.(mid(r.similarity))
                W \ ((Complex{BigFloat}.(B) \ Complex{BigFloat}.(A)) * W)
            end
            @test all(abs.(M - mid(r.transformed)) .<= rad(r.transformed) .* (1 + 1e-12))
        end
        method === :rump2022aschur &&
            @test opnorm(mid(r.similarity)' * mid(r.similarity) - I) < 1e-12
        # A Y = B Y M on each certified cluster: the residual of the midpoints against the radii
        for i in eachindex(r.clusters)
            r.certified[i] || continue
            Y, Mi = r.subspaces[i], r.blocks[i]
            res = BallMatrix(ComplexF64.(A)) * Y - BallMatrix(ComplexF64.(B)) * Y * Mi
            @test all(abs.(mid(res)) .<= rad(res) .* (1 + 1e-12))
        end
        # the block resolvent floor is a lower bound of σ_min(B⁻¹A − zI)
        f = block_resolvent_floor(r)
        C = ComplexF64.(B) \ ComplexF64.(A)
        for z in (0.3 + 2.0im, -4.0 + 0.5im, 7.0 + 0im)
            @test 0 <= sigma_min_floor(f, z; near = true) <= minimum(svdvals(C - z * I)) * (1 + 1e-9)
        end
    end
    # a ball pencil: the discs hold the eigenvalues of members of the two balls
    A, B = cases[1]
    r = verifyeigall(BallMatrix(A, fill(1e-8, 8, 8)), BallMatrix(B, fill(1e-8, 8, 8)); method = :rump2022a)
    for _ in 1:10
        Ap = A + 1e-8 * (2 * rand(rng, 8, 8) .- 1)
        Bp = B + 1e-8 * (2 * rand(rng, 8, 8) .- 1)
        λ = setprecision(() -> eigvals(Complex{BigFloat}.(Bp) \ Complex{BigFloat}.(Ap)), BigFloat, 512)
        @test all(l -> any(i -> abs(l - r.centers[i]) <= r.radii[i], eachindex(r.clusters)), λ)
    end
    # a singular B: nothing is certified, nothing is thrown, no transformed matrix is claimed
    Bs = Matrix(Diagonal([1.0, 1.0, 1.0, 0.0]))
    for method in methods
        r = verifyeigall(BallMatrix(randn(rng, 4, 4)), BallMatrix(Bs); method)
        @test count(r.certified) == 0 && !r.spectrum_covered
        @test all(isinf, r.radii)
        @test_throws ArgumentError block_resolvent_floor(r)
    end
    @test_throws ArgumentError verifyeigall(BallMatrix(A), BallMatrix(B); method = :rump2022aneumann)
end
