# The singular-value decay of the Belousov-Zhabotinsky operator A = N∘L at 2^12, for the four
# noise sizes ξ = 1e-1, 1e-2, 1e-3, 1e-4. The noise half-width l = round(ξ·2^12) is the smoothing
# parameter of the family, so this is the one-parameter sweep of the regime.
#
# The singular values are dense `svdvals` of the assembled A = N·mid(L), not GKL Ritz values, so
# every index is exact to floating point; the eigenvalues are a dense `eigvals` of the same matrix.
#
#   OPENBLAS_NUM_THREADS=16 julia --project=. bench/bz/decay_bz.jl

include(joinpath(@__DIR__, "bzcommon.jl"))
using Serialization

BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "16")))

const KE = 12
const XIS = [1e-1, 1e-2, 1e-3, 1e-4]
const DECAY = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra",
    "decay")
mkpath(DECAY)

k = 2^KE
L, binfo = build_L(k)
@info "L" k nnz = binfo.nnz cached = get(binfo, :cached, false)

out = NamedTuple[]
for ξ in XIS
    l = noise_halfwidth(ξ, k)
    t0 = time()
    A = dense_A(L, l)
    t_build = time() - t0
    t0 = time()
    s = svdvals(A)
    t_svd = time() - t0
    t0 = time()
    λ = eigvals(A)
    t_eig = time() - t0
    λ = λ[sortperm(abs.(λ); rev = true)]
    push!(out, (; ke = KE, n = k, ξ, l, svals = s, eigs = λ, t_build, t_svd, t_eig))
    @printf("ξ = %.0e  l = %4d  s1 = %.4e  s_401/s1 = %.4e  s_801/s1 = %.4e  |λ2| = %.6f  (%.1f s)\n",
        ξ, l, s[1], s[401] / s[1], s[801] / s[1], abs(λ[2]), t_build + t_svd + t_eig)
    flush(stdout)
end

Serialization.serialize(joinpath(DECAY, "bz_decay_k$(KE).jls"), out)

open(joinpath(DECAY, "bz_decay_k$(KE).csv"), "w") do io
    println(io, "ke,n,xi,l,s1,s43_over_s1,s87_over_s1,s101_over_s1,s201_over_s1,s401_over_s1,",
        "s801_over_s1,abs_lambda2")
    for r in out
        s = r.svals
        @printf(io, "%d,%d,%.0e,%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n",
            r.ke, r.n, r.ξ, r.l, s[1], s[43] / s[1], s[87] / s[1], s[101] / s[1], s[201] / s[1],
            s[401] / s[1], s[801] / s[1], abs(r.eigs[2]))
    end
end

println("wrote ", joinpath(DECAY, "bz_decay_k$(KE).csv"))
