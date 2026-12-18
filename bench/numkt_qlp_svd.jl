# sec:numqlp and sec:numkt on frames of def:Q. The joined matrix [W_λ | V_σ | U_σ] is built as
# two_sided_frame builds it (eigendirections with |λ| > R, Leig = 200; leading ks GKL singular
# vectors, Lsv = 2ks + 60). sec:numqlp: the frame from rrqr_frame (column-pivoted QR, def:Q), from a
# direct SVD of the joined matrix, and from QLP (pivoted QR of the transpose of the first R), all at
# droptol 1e-8; γ2 certified by certify_split (Gram route, order 1). sec:numkt: on the QR frame,
# the dense far block G22 = P⊥AP⊥, H = G22*G22, k Lanczos steps on H, and the two-level bound of
# cor:selfadj with the trace of H22 at order m = 8; dense and uncertified, as before.
# R is the modulus of the rfrac-th eigenvalue. Operators of bench/pseudospectra_ops.jl.
#
#   JULIA_NUM_THREADS=8 OPENBLAS_NUM_THREADS=4 julia --project=bench bench/numkt_qlp_svd.jl
using RigorousPseudospectra
using LinearAlgebra, Random, Printf
const RP = RigorousPseudospectra
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "4")))

const CASES = [("rdb200", 15, 10), ("rdb800l", 15, 10), ("rdb2048", 15, 10), ("nos3", 10, 8),
    ("olm1000", 15, 10), ("grcar500", 15, 10), ("kahan500", 15, 10), ("davies200", 10, 8),
    ("airy200", 10, 8), ("orrsom200", 10, 8), ("landau400", 15, 10), ("hatano2000", 15, 10),
    ("convdiff_cheb200", 10, 8)]
const TOL = 1e-8
const KS = [10, 20, 30, 40, 50, 60, 70, 80]

function qlp_basis(M, tol)
    F1 = qr(M, ColumnNorm())
    F2 = qr(collect(Matrix(F1.R)'), ColumnNorm())
    ld = abs.(diag(Matrix(F2.R)'))
    r = count(>(tol * ld[1]), ld)
    Q = Matrix(F1.Q)[:, 1:size(F1.R, 1)][:, F2.p]
    return Matrix(qr(Q[:, 1:r]).Q)[:, 1:r]
end
function svd_basis(M, tol)
    F = svd(M)
    r = count(>(tol * F.S[1]), F.S)
    return F.U[:, 1:r]
end
function lanczos_herm(H, v0, kmax)
    n = length(v0)
    V = zeros(ComplexF64, n, kmax); α = zeros(kmax); β = zeros(kmax - 1)
    v = v0 / norm(v0); V[:, 1] = v
    w = H * v; α[1] = real(v' * w); w -= α[1] * v
    for j in 2:kmax
        β[j-1] = norm(w); v = w / β[j-1]
        for i in 1:(j-1); v -= (V[:, i]' * v) * V[:, i]; end
        v /= norm(v); V[:, j] = v
        w = H * v; α[j] = real(v' * w); w -= α[j] * v + β[j-1] * V[:, j-1]
    end
    return V, α, β
end

function main()
    qlp_rows = String[]; kt_rows = String[]
    for (nm, ks, rfrac) in CASES
        t0 = time()
        o = PS_CATALOGUE[nm]()
        A = Matrix{ComplexF64}(o.A)
        n = o.n
        R = sort(abs.(eigvals(A)); rev = true)[rfrac]
        op = RP.LinOp(o.A)
        Wλ = first(RP.eigendirections(o.matvec, n, R; L = 200, T = op.T))
        Vr, Ul, _ = RP.gkl(o.matvec, o.adjoint, n, min(n, 2ks + 60); T = op.T)
        k = min(ks, size(Vr, 2))
        M = hcat(Wλ, Vr[:, 1:k], Ul[:, 1:k])
        frames = (RP.rrqr_frame(M; droptol = TOL), svd_basis(M, TOL), qlp_basis(M, TOL))
        dims = Int[]; g2s = Float64[]
        for Q in frames
            sc = RP.certify_split(op, Q; target = R, compression = :none, order = 1)
            push!(dims, sc.k); push!(g2s, sc.γ2)
        end
        push!(qlp_rows, @sprintf("%s & %d & %d & %d & %.3e & %.3e & %.3e", nm, dims..., g2s...))
        # numkt on the QR frame
        Q = frames[1]
        P = Matrix{ComplexF64}(I, n, n) - Q * Q'
        G22 = P * A * P
        H = Hermitian(G22' * G22)
        tru = sqrt(maximum(eigvals(H)))
        Random.seed!(1)
        V, α, β = lanczos_herm(Matrix(H), randn(ComplexF64, n), maximum(KS))
        out = String[]
        for kk in KS
            θ1 = maximum(eigvals(SymTridiagonal(α[1:kk], β[1:kk-1])))
            βk = β[kk-1]
            Pk = Matrix{ComplexF64}(I, n, n) - V[:, 1:kk] * V[:, 1:kk]'
            ev22 = max.(eigvals(Hermitian(Pk * Matrix(H) * Pk)), 0.0)
            hbar = sum(ev22 .^ 8)^(1 / 8)
            if θ1 > hbar
                b = θ1 + hbar; c = θ1 * hbar - βk^2; d = b^2 - 4c
                lp = d >= 0 ? (b + sqrt(d)) / 2 : Inf
                push!(out, @sprintf("%.3f", sqrt(max(lp, θ1)) / tru))
            else
                push!(out, "inf")
            end
        end
        push!(kt_rows, nm * " & " * join(out, " & "))
        @printf("%s n=%d R=%.6g dimQ(QR,SVD,QLP)=%s γ2=%s  numkt %s  (%.1f s)\n", nm, n, R,
            string(dims), string(g2s), join(out, " "), time() - t0)
        flush(stdout)
    end
    println("\nQLP TABLE"); foreach(println, qlp_rows)
    println("\nKT TABLE"); foreach(println, kt_rows)
end
main()
