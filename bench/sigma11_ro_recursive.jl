# Provenance: this script was first run from the session scratchpad on 2026-12-15, uncommitted; the
# numbers on the recursive variants reported in the project thread that day came from that run and
# have no committed code behind them. It is committed here so that it is not lost; it has not been
# run from this commit.
#
#   OPENBLAS_NUM_THREADS=1 julia +1.12 --project=bench bench/sigma11_ro_recursive.jl
#
# Recursive block bound on ‖(T − zI)⁻¹‖ for upper triangular T, hybrid with a verified SVD
# on the leaves. U = [A B; 0 D] ⇒ U⁻¹ = [I −A⁻¹B; 0 I] diag(A⁻¹, D⁻¹), so
#   ‖U⁻¹‖ ≤ ψ(μ) max(‖A⁻¹‖, ‖D⁻¹‖),  μ ≥ ‖A⁻¹B‖   (RO2024 (4) with C = 0, ψ of Lemma 1.2),
# and the same with [A⁻¹ 0; 0 D⁻¹][I −BD⁻¹; 0 I], μ ≥ ‖BD⁻¹‖; the smaller is taken.
# mode :crude  μ = min(‖A⁻¹‖, ‖D⁻¹‖)·‖B‖, ‖B‖ precomputed (independent of z)
# mode :solve  μ ≥ ‖A⁻¹B‖ from BallArithmetic's backward_substitution enclosure
using CertifiedPseudospectra, BallArithmetic, LinearAlgebra, JLD2, Printf
using CertifiedPseudospectra: CertifScripts
include(joinpath(@__DIR__, "matrices.jl"))
BLAS.set_num_threads(1)
F = expanduser("~/ResearchData/KrylovPseudospectra_Data/pseudospectra/reach/frames")
ld(f) = jldopen(joinpath(F, f)) do d; (ComplexF64.(d["G11/mid"]), Float64(d["meta/R"])); end

# the tree of index ranges, by bisection down to leaves of size ≤ b; ‖B‖ for each internal node
function tree(T, lo, hi, b)
    hi - lo + 1 <= b && return (lo, hi, nothing, nothing, 0.0)
    mid_ = (lo + hi) ÷ 2
    nB = upper_bound_L2_opnorm(BallMatrix(T[lo:mid_, (mid_+1):hi]))
    return (lo, hi, tree(T, lo, mid_, b), tree(T, mid_+1, hi, b), nB)
end
leafinv(U) = size(U, 1) == 1 ? (d = U[1, 1]; m = sub_down(abs_down(mid(d)), rad(d)); m > 0 ? div_up(1.0, m) : Inf) :
             BallArithmetic.svd_bound_L2_opnorm_inverse(U)
function rec(node, U, mode)
    lo, hi, L, R, nB = node
    L === nothing && return leafinv(U[lo:hi, lo:hi])
    a, d = rec(L, U, mode), rec(R, U, mode)
    (isfinite(a) && isfinite(d)) || return Inf
    if mode === :crude
        μ = mul_up(min(a, d), nB)
    else
        m = L[2]
        μ = collatz_upper_bound_L2_opnorm(backward_substitution(U[lo:m, lo:m], U[lo:m, (m+1):hi]))
    end
    return mul_up(psi_schur_factor(μ), max(a, d))
end
function shifted(T, z)
    k = size(T, 1); C = copy(T); Rr = zeros(k, k)
    for i in 1:k; b = Ball(C[i, i]) - Ball(z); C[i, i] = mid(b); Rr[i, i] = rad(b); end
    BallMatrix(C, Rr)
end
cases = [("grcar_k64", ComplexF64.(grcar(64, 3)), 1.2 * opnorm(grcar(64, 3))),
    ("airy k61", ld("certify_feasible.airy200.qr.N32.nighthawk.jld2")...),
    ("davies k62", ld("certify_feasible.davies200.qr.N30.nighthawk.jld2")...),
    ("orrsom k69", ld("certify_feasible.orrsom200.qr.N7.nighthawk.jld2")...),
    ("grcar500 k173", ld("effective_frame.grcar500.qr.N250.nighthawk.jld2")...)]
NZ = 16
for (name, M, r) in cases
    k = size(M, 1); G = BallMatrix(M); zs = [r * cis(2π * j / NZ) for j in 0:(NZ-1)]
    S, eF, eT, _, _ = CertifScripts.compute_schur_and_error(G)
    T = Matrix{ComplexF64}(S.T)
    svdlo(z) = (s = svdbox(G - Ball(z, 0.0) * I)[end]; mid(s) - rad(s))
    svdlo(zs[1]); ref = [svdlo(z) for z in zs]; tsvd = @elapsed [svdlo(z) for z in zs]
    @printf("\n%s: k = %d, svdbox per z %.3g s\n", name, k, tsvd / NZ)
    for mode in (:crude, :solve), b in (1, 4, 8, 16, 32)
        b >= k && continue
        tr = tree(T, 1, k, b)
        depth = ceil(Int, log2(k / b))
        f(z) = (RT = rec(tr, shifted(T, z), mode); RG = CertifScripts.schur_to_original_resolvent_defects(RT, eF, eT; zmax = abs(z)); isfinite(RG) ? 1 / RG : 0.0)
        f(zs[1]); v = [f(z) for z in zs]; t = @elapsed [f(z) for z in zs]
        q = sort(v ./ ref)
        @printf("  %-6s leaf ≤ %-3d depth %d  per z %.3g s  ratio min %.3g median %.3g\n", mode, b, depth, t / NZ, q[1], q[NZ ÷ 2])
    end
end
