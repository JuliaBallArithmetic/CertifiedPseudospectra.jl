# The floating-point couplings of the Belousov-Zhabotinsky family at one frame size, so that they
# can be put beside the singular values of `bench/bz/decay_bz.jl`.
#
# For each ξ: the frame of def:Q with `ks` singular directions per side and one leading eigenvalue
# class outside R, then `float_split_estimates`, which returns the floating-point
# γ1 = ‖(I − QQ*)A*Q‖, γ2 = ‖(I − QQ*)AQ‖, the trace estimate ĝ of ‖G22‖ and σ11(R). Nothing here
# is certified; these are the estimates the depth search of sec:depth itself uses.
#
#   OPENBLAS_NUM_THREADS=16 julia -t 16 --project=. bench/bz/bz_couplings.jl [ks]

include(joinpath(@__DIR__, "bzcommon.jl"))
using Serialization

const KS = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 200
const KE = 12
const XIS = [1e-1, 1e-2, 1e-3, 1e-4]
const NEIG = 5
const DECAY = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra",
    "decay")
mkpath(DECAY)

classes(λ; tol = 1e-8) = begin
    a = sort(abs.(λ); rev = true)
    out = Float64[]
    for x in a
        (isempty(out) || abs(x - out[end]) > tol * max(1.0, x)) && push!(out, x)
    end
    out
end

k = 2^KE
L, _ = build_L(k)
out = NamedTuple[]
for ξ in XIS
    l = noise_halfwidth(ξ, k)
    Amul, Aadj, η, _ = make_operator(L, l)
    op = RP.LinOp(Amul, Aadj, k; epsA = 0.0, etaA = η)
    cl = classes(RP._ritz_leading(Amul, k, Float64; L = max(120, 6NEIG)))
    R = sqrt(cl[NEIG] * cl[NEIG + 1])
    Q, fi = RP.two_sided_frame(Amul, Aadj, k, R; ks = KS, Leig = max(120, 6NEIG),
        Lsv = min(k, 2KS + 60), T = Float64)
    e = RP.float_split_estimates(op, Q, R)
    push!(out, (; ξ, l, ks = KS, dimQ = size(Q, 2), R, e.g, e.γ1, e.γ2, e.σ11, e.rule))
    @printf("ξ = %.0e  l = %4d  dim Q = %3d  R = %.5f  ĝ = %.4e  γ1 = %.4e  γ2 = %.4e  σ11 = %.4e  rule %s\n",
        ξ, l, size(Q, 2), R, e.g, e.γ1, e.γ2, e.σ11, e.rule)
    flush(stdout)
end
Serialization.serialize(joinpath(DECAY, "bz_couplings_ks$(KS).jls"), out)
println("wrote ", joinpath(DECAY, "bz_couplings_ks$(KS).jls"))
