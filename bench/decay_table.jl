# The singular-value decay of the operators of `bench/pseudospectra_ops.jl`, against the outcome
# the certified pipeline reached at the target of ten eigenvalues outside R.
#
# For n ≤ 2200 the singular values are the dense `svdvals`; otherwise they are the Ritz singular
# values of a Golub-Kahan-Lanczos bidiagonalisation of length `L` (`gkl`), which interlace the true
# ones from below, so `#{s_i > R}` read off them is a lower bound. rdb5000 is done both ways so
# that the gap between the two is visible.
#
# The certified numbers (R, dim Q, ḡ, γ1, γ2 and the outcome) are read from the CSVs written by
# `bench/pseudospectra_run.jl` on 2026-09-12; nothing certified is recomputed here.
#
#   JULIA_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 julia --project=bench bench/decay_table.jl

using RigorousPseudospectra
using LinearAlgebra
using Printf
import Serialization

BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "16")))

include(joinpath(@__DIR__, "pseudospectra_ops.jl"))

const OUT = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra")
const DECAY = joinpath(OUT, "decay")
mkpath(DECAY)

const DENSE_MAX = 2200

# --- the certified rows, read back from the CSVs --------------------------------------------------

function readcsv(path)
    lines = readlines(path)
    hdr = split(lines[1], ',')
    rows = [Dict(zip(hdr, split(l, ','))) for l in lines[2:end] if !isempty(strip(l))]
    return rows
end

num(r, k) = parse(Float64, r[k])
int(r, k) = round(Int, parse(Float64, r[k]))

"""
The outcome the run reached at this target, in the order the pipeline reaches it:

* `region fails`   — ḡ > R, so no point of {|z| ≥ R} is in the region of thm:assembly;
* `hypothesis fails` — ḡ < R but γ1γ2 ≥ σ11σ22 somewhere on |z| = R;
* `count unreadable` — the hypothesis holds on the circle but the enclosure of G11 gives no count;
* `discs not closed` — the count is certified but cor:agree fails (some component is not isolated);
* `closed` — the count and every isolation disc of cor:agree.
"""
function outcome(circ, cnt)
    circ["region_ok"] == "true" || return "region fails"
    circ["hyp_ok"] == "true" || return "hypothesis fails"
    int(cnt, "certified_count") < 0 && return "count unreadable"
    cnt["agree_ok"] == "true" || return "discs not closed"
    return "closed"
end

frames = readcsv(joinpath(OUT, "frame.csv"))
circles = readcsv(joinpath(OUT, "circle.csv"))
counts = readcsv(joinpath(OUT, "counts.csv"))

pick(rows, name) = only(filter(r -> r["op"] == name && r["target"] == "10", rows))

# --- the operators, in the order of the catalogue --------------------------------------------------

const ORDER = ["rdb200", "rdb800l", "rdb2048", "rdb5000", "grcar500", "convdiff_cheb200",
    "davies200", "kahan500", "airy200", "orrsom200", "landau400", "hatano2000", "qh1484",
    "nos3", "olm1000", "convdiff_fd_50x200", "convdiff_fd_100x400"]

function getop(name)
    if name == "convdiff_fd_50x200"
        return ps_free_operator(50, 200)
    elseif name == "convdiff_fd_100x400"
        return ps_free_operator(100, 400)
    end
    return ps_operator(name)
end

"Ritz singular values of `L` GKL steps, decreasing."
function ritz_svals(o, L)
    T = (o.A !== nothing && eltype(o.A) <: Complex) ? ComplexF64 : Float64
    _, _, σ = gkl(o.matvec, o.adjoint, o.n, L; T)
    return sort(Float64.(σ); rev = true)
end

results = NamedTuple[]

for name in ORDER
    fr = pick(frames, name)
    ci = pick(circles, name)
    co = pick(counts, name)
    k = int(fr, "dimQ")
    R = num(fr, "R")
    n = int(fr, "n")
    o = getop(name)
    @assert o.n == n "$name: n = $(o.n) but the CSV says $n"
    local s, how, t
    if n <= DENSE_MAX
        t = @elapsed s = svdvals(Matrix(o.A))
        how = "dense"
    else
        L = min(n, max(2k + 1 + 200, 3k))
        t = @elapsed s = ritz_svals(o, L)
        how = "gkl L = $L"
    end
    s = Float64.(s)
    idx(i) = i <= length(s) ? s[i] / s[1] : NaN
    r = (; name, n, k, R, gbar = num(fr, "gbar"), γ1 = num(fr, "gamma1"), γ2 = num(fr, "gamma2"),
        γ1γ2 = num(ci, "gamma1gamma2"), s1 = s[1], sk1 = idx(k + 1), s2k1 = idx(2k + 1),
        nabove = count(>(R), s), nsv = length(s), how, t,
        outcome = outcome(ci, co), svals = s)
    push!(results, r)
    @printf("%-20s n=%6d dimQ=%4d  s_{k+1}/s1=%.3e  s_{2k+1}/s1=%.3e  #{s>R}=%5d  %-10s %s\n",
        name, n, k, r.sk1, r.s2k1, r.nabove, r.how, r.outcome)
    flush(stdout)
end

# rdb5000 dense, as a check on how far the Ritz values fall below the true singular values
let o = ps_operator("rdb5000"), fr = pick(frames, "rdb5000")
    k = int(fr, "dimQ"); R = num(fr, "R")
    t = @elapsed s = Float64.(svdvals(Matrix(o.A)))
    push!(results, (; name = "rdb5000_dense", n = o.n, k, R, gbar = num(fr, "gbar"),
        γ1 = num(fr, "gamma1"), γ2 = num(fr, "gamma2"),
        γ1γ2 = num(pick(circles, "rdb5000"), "gamma1gamma2"), s1 = s[1],
        sk1 = s[k + 1] / s[1], s2k1 = s[2k + 1] / s[1], nabove = count(>(R), s), nsv = length(s),
        how = "dense (check)", t, outcome = "region fails", svals = s))
    @printf("%-20s n=%6d dimQ=%4d  s_{k+1}/s1=%.3e  s_{2k+1}/s1=%.3e  #{s>R}=%5d  dense check\n",
        "rdb5000", o.n, k, s[k + 1] / s[1], s[2k + 1] / s[1], count(>(R), s))
end

Serialization.serialize(joinpath(DECAY, "decay.jls"), results)

open(joinpath(DECAY, "decay.csv"), "w") do io
    println(io, "op,n,dimQ,R,gbar,gamma1,gamma2,gamma1gamma2,s1,sk1_over_s1,s2k1_over_s1,",
        "n_above_R,frac_above_R,nsv,method,time,outcome")
    for r in results
        @printf(io, "%s,%d,%d,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%d,%.6g,%d,%s,%.3f,%s\n",
            r.name, r.n, r.k, r.R, r.gbar, r.γ1, r.γ2, r.γ1γ2, r.s1, r.sk1, r.s2k1,
            r.nabove, r.nabove / r.n, r.nsv, r.how, r.t, r.outcome)
    end
end

println("\nwrote ", joinpath(DECAY, "decay.csv"), " and decay.jls")
