# The far-block bound eq:mincert against a bound from the central moments of the squared singular
# values (Samuelson's inequality and its higher-moment form), on the frames of tab:gbar.
#
# For x_1, ..., x_N real with mean μ and M_{2r} = Σ (x_i − μ)^{2r}, every x_j satisfies
#
#     |x_j − μ| ≤ ( c_{N,r} M_{2r} )^{1/2r},   c_{N,r} = (N−1)^{2r−1} / (1 + (N−1)^{2r−1}),
#
# Samuelson (1968, JASA 63, p. 1522) at r = 1, Sharma-Kumar-Saini (arXiv:1409.0096, Lemma 1.5 and
# Theorem 2.4) for r ≥ 1. Applied to the N = n − dim Q eigenvalues σ_i² of H = G22* G22 on ran P⊥
# (G22 vanishes on ran Q, so the other dim Q are zero), it gives
#
#     ‖G22‖ ≤ mom_r := ( μ + (c_{N,r} M_{2r})^{1/2r} )^{1/2},   r = 1, …, 4,
#
# which uses tr H, …, tr H^{2r}, the traces the sweep of order 8 forms.
#
# WHAT THIS IS: a floating-point measurement of how far that bound would sit from ‖G22‖, not a
# certificate. The σ_i come from a dense svdvals of G22, and M_{2r} is formed from them directly. A
# certified version would form M_{2r} from enclosures of the power sums tr H^ℓ, through the signed
# sum Σ_ℓ C(2r, ℓ) tr H^ℓ (−μ)^{2r−ℓ}; the column amp_r records Σ_ℓ C(2r, ℓ) tr H^ℓ μ^{2r−ℓ} / M_{2r},
# the factor by which a relative error in the traces is amplified in M_{2r}.
#
# Beside it, from the same floating-point σ_i: trace_f = min_{t ≤ 8} (tr H^t)^{1/2t}, the trace part
# of eq:mincert without rounding; and from the certificate saved by effective_frame.jl: gbar (the
# certified ḡ), the least of its trace bounds and the least of its interpolation bounds.
#
# Input: the frames effective_frame.<op>.qr.N*.<host>.jld2 in PSOUT/reach/frames (the frames of
# tab:gbar). Output, in PSOUT/moment_bound:
#   data/moment_bound.<host>.tsv    one row per frame
#   logs/moment_bound.<host>.log    provenance, the medians per operator, the wall time
#
#   JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=8 julia +1.12 --project=bench bench/moment_bound.jl [ops]
using CertifiedPseudospectra, LinearAlgebra, Printf, JLD2, Statistics
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
include(joinpath(@__DIR__, "datadir.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "8")))

const SCRIPT = splitext(basename(@__FILE__))[1]
const HOST = readchomp(`hostname -s`)
const FRAMES = joinpath(PSOUT, "reach", "frames")
const OUT = joinpath(PSOUT, "moment_bound")
const OPS = length(ARGS) >= 1 ? split(ARGS[1], ",") :
    ["landau400", "qh1484", "convdiff_cheb200", "airy200", "davies200", "orrsom200", "rdb200",
     "kahan500", "olm1000", "nos3", "grcar500", "hatano2000", "rdb800l", "rdb2048"]
const RMAX = 4

"""
    moment_bounds(x, rmax) -> (bounds, amps)

For the nonnegative x (the squared singular values on ran P⊥), the upper bounds
`sqrt(μ + (c_{N,r} M_{2r})^{1/2r})` on `sqrt(maximum(x))`, r = 1, …, rmax, and the amplification
factors `Σ_ℓ C(2r,ℓ) p_ℓ μ^{2r−ℓ} / M_{2r}`, with p_ℓ = Σ x_i^ℓ. Floating point, not certified.
"""
function moment_bounds(x::Vector{Float64}, rmax::Int)
    N = length(x)
    μ = sum(x) / N
    p = [sum(x .^ ℓ) for ℓ in 0:(2rmax)]          # p[ℓ+1] = Σ x^ℓ
    bounds = Float64[]
    amps = Float64[]
    for r in 1:rmax
        M = sum((x .- μ) .^ (2r))
        c = 1 / (1 + float(N - 1)^(-(2r - 1)))
        push!(bounds, sqrt(μ + (c * M)^(1 / (2r))))
        push!(amps, sum(binomial(2r, ℓ) * p[ℓ + 1] * μ^(2r - ℓ) for ℓ in 0:(2r)) / M)
    end
    return bounds, amps
end

function main()
    mkpath(joinpath(OUT, "data"))
    mkpath(joinpath(OUT, "logs"))
    commit = readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`)
    dirty = !isempty(readchomp(`git -C $(@__DIR__) status --porcelain --untracked-files=no`))
    lg = open(joinpath(OUT, "logs", "$(SCRIPT).$(HOST).log"), "w")
    say(s) = (println(s); println(lg, s); flush(lg))
    say("# bench/$(SCRIPT).jl, CertifiedPseudospectra commit $(commit)$(dirty ? "+dirty" : ""), host $(HOST), " *
        "Julia threads $(Threads.nthreads()), BLAS threads $(BLAS.get_num_threads()), " *
        "$(Libc.strftime("%Y-%m-%dT%H:%M:%S", time()))")
    io = open(joinpath(OUT, "data", "$(SCRIPT).$(HOST).tsv"), "w")
    println(io, join(vcat(["operator", "n", "N", "R", "dimQ", "Nlist", "normG22", "gbar",
        "trace_cert", "interp_cert", "trace_f"], ["mom$r" for r in 1:RMAX],
        ["amp$r" for r in 1:RMAX], ["frame_file"]), '\t'))
    t0 = time()
    for name in OPS
        o = ps_operator(String(name))
        A = Matrix(o.A)
        n = size(A, 1)
        files = sort(filter(f -> startswith(f, "effective_frame.$(name).qr.N") &&
            endswith(f, ".$(HOST).jld2"), readdir(FRAMES)))
        rows = NamedTuple[]
        for f in files
            d = jldopen(joinpath(FRAMES, f), "r") do h
                (Q = h["frame/Q"], R = h["meta/R"], N = h["meta/config/N"], gbar = h["far/gbar"],
                 gt = h["far/gbar_trace"], gi = h["far/gbar_interp_order"])
            end
            k = size(d.Q, 2)
            k == 0 && continue
            Qo = Matrix(qr(d.Q).Q)[:, 1:k]
            QA = Qo' * A
            AQ = A * Qo
            G22 = A - Qo * QA - AQ * Qo' + Qo * (QA * Qo) * Qo'
            s = svdvals(G22)
            x = s[1:(n - k)] .^ 2
            trace_f = minimum((sum(x .^ t))^(1 / (2t)) for t in 1:8)
            mb, amp = moment_bounds(x, RMAX)
            row = (; name, n, N = d.N, R = d.R, k, Nl = n - k, g22 = s[1], gbar = d.gbar,
                tc = isempty(d.gt) ? NaN : minimum(d.gt), ic = isempty(d.gi) ? NaN : minimum(d.gi),
                trace_f, mb, amp, f)
            push!(rows, row)
            println(io, join(vcat([name, n, d.N, @sprintf("%.17g", d.R), k, n - k],
                [@sprintf("%.17g", v) for v in (s[1], d.gbar, row.tc, row.ic, trace_f)],
                [@sprintf("%.17g", v) for v in mb], [@sprintf("%.6g", v) for v in amp], [f]), '\t'))
            flush(io)
        end
        isempty(rows) && (say("$(name): no frames"); continue)
        rat(v) = [r.g22 > 0 ? v(r) / r.g22 : NaN for r in rows]
        med(v) = median(filter(!isnan, rat(v)))
        best_mom = r -> minimum(r.mb)
        say(@sprintf("%-17s frames %4d  median ratio to ‖G22‖: gbar %.4f  trace_f %.4f  mom1 %.4f  mom2 %.4f  mom3 %.4f  mom4 %.4f  min(mom) %.4f  min(trace_f,mom) %.4f  | max amp4 %.3g",
            name, length(rows), med(r -> r.gbar), med(r -> r.trace_f), med(r -> r.mb[1]),
            med(r -> r.mb[2]), med(r -> r.mb[3]), med(r -> r.mb[4]), med(best_mom),
            med(r -> min(r.trace_f, best_mom(r))), maximum(r.amp[end] for r in rows)))
    end
    close(io)
    say(@sprintf("# wall time %.1f s", time() - t0))
    close(lg)
end

main()
