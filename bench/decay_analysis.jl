# The decay-against-outcome table: joins the singular values of `bench/decay_table.jl` with the
# certified numbers of `bench/pseudospectra_run.jl` (2026-09-12) and prints the markdown table used
# in the report, together with the two comparisons the frame is supposed to obey,
# γ1 ≤ s_{k+1}(A) and ḡ ≥ s_{2k+1}(A), measured rather than assumed.
#
# `ks` is the number of singular directions per side the frame actually carries, which is smaller
# than dim Q because the frame of def:Q also carries eigendirections; s_{ks+1} is therefore the
# index at which the coupling can be expected to sit, and it is reported beside s_{k+1}.
#
#   julia --project=bench bench/decay_analysis.jl

using Printf
import Serialization

const OUT = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra")
const DECAY = joinpath(OUT, "decay")

function readcsv(path)
    lines = readlines(path)
    hdr = split(lines[1], ',')
    return [Dict(zip(hdr, split(l, ','))) for l in lines[2:end] if !isempty(strip(l))]
end
num(r, k) = parse(Float64, r[k])
int(r, k) = round(Int, parse(Float64, r[k]))
pick(rows, name) = only(filter(r -> r["op"] == name && r["target"] == "10", rows))

frames = readcsv(joinpath(OUT, "frame.csv"))
res = Serialization.deserialize(joinpath(DECAY, "decay.jls"))

fmt(x) = isnan(x) ? "--" : (x == 0 ? "0" : @sprintf("%.3e", x))
fmt2(x) = isnan(x) ? "--" : @sprintf("%.4g", x)

rows = String[]
raw = NamedTuple[]
for r in res
    base = r.name == "rdb5000_dense" ? "rdb5000" : r.name
    fr = pick(frames, base)
    ks = int(fr, "ks")
    s = r.svals
    at(i) = (i >= 1 && i <= length(s)) ? s[i] : NaN
    sk1 = at(r.k + 1)
    s2k1 = at(2r.k + 1)
    sks1 = at(ks + 1)
    push!(raw, (; r.name, r.n, r.k, ks, r.R, r.gbar, r.γ1, r.γ2, r.γ1γ2, s1 = r.s1,
        sk1, s2k1, sks1, r.nabove, r.nsv, r.how, r.outcome,
        g1_over_sk1 = r.γ1 / sk1, g1_over_sks1 = r.γ1 / sks1, gbar_over_s2k1 = r.gbar / s2k1))
    push!(rows, @sprintf("| %s | %d | %d | %d | %s | %s | %s | %d | %.3g | %s | %s | %s | %s |",
        r.name, r.n, r.k, ks, fmt(sk1 / r.s1), fmt(s2k1 / r.s1), fmt(sks1 / r.s1),
        r.nabove, r.nabove / r.n, fmt2(r.γ1 / sk1), fmt2(r.γ1 / sks1), fmt2(r.gbar / s2k1),
        r.outcome))
end

println("| operator | n | dim Q | ks | s_{k+1}/s_1 | s_{2k+1}/s_1 | s_{ks+1}/s_1 | #{s_i > R} | ",
    "fraction of n | γ1/s_{k+1} | γ1/s_{ks+1} | ḡ/s_{2k+1} | outcome |")
println("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
foreach(println, rows)

println("\n\n### the certified numbers beside them\n")
println("| operator | R | ḡ | ḡ/R | γ1 | γ2 | γ1γ2 | s_1 | R/s_1 |")
println("|---|---|---|---|---|---|---|---|---|")
for r in raw
    @printf("| %s | %.6g | %.6g | %.4g | %.4g | %.4g | %.4g | %.6g | %.4g |\n",
        r.name, r.R, r.gbar, r.gbar / r.R, r.γ1, r.γ2, r.γ1γ2, r.s1, r.R / r.s1)
end

println("\n\n### where γ1 exceeds s_{k+1}(A)\n")
for r in raw
    r.g1_over_sk1 > 1 || continue
    @printf("%-16s γ1 = %.4g, s_{k+1} = %.4g (ratio %.3g), s_{ks+1} = %.4g (ratio %.3g)\n",
        r.name, r.γ1, r.sk1, r.g1_over_sk1, r.sks1, r.g1_over_sks1)
end

Serialization.serialize(joinpath(DECAY, "decay_joined.jls"), raw)
