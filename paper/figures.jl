# The figures of the numerics section of the paper.
#
#   fig:necessary   the necessary condition of prop:frame, operator by operator: at the gap radius
#                   with N eigenvalues outside, d_min = min{d : σ_{2d+1}(A) < R} is the least frame
#                   dimension at which ḡ < R is possible; points with N <= n/2 and d_min >= 1, red
#                   where d_min > N. Drawn here from the record of bench/reach_diagnostic.jl (or,
#                   with SOURCE=october, from the deposited reach/reach_diagnostic.nighthawk.csv).
#   fig:certmap, fig:certmapb, fig:bzmap   the maps of bench/paper_maps.jl and
#                   bench/draw_bz_map.jl, which draw them themselves into images/; this script only copies them (below).
#
# Written: images/figures.reach_necessary.<source>.<commit>.<host>.pdf in the dataset directory of
# bench/datadir.jl. With PAPER=<directory> (the figures/ of the paper), the files the paper includes
# are copied there under the names it uses: reach_necessary.pdf, and with SOURCE=records also
# map_davies200.pdf, map_rdb800l.pdf and map_bz_exp5.pdf from the latest images of this host.
#
#   wrun [SOURCE=october] [PAPER=$HOME/Write/KrylovPseudospectra/figures] paper/figures.jl
#                                                    (wrun --cmd 'julia +1.12 --project=paper')
#
# This is scripts/plot_reach_necessary.jl of the paper's repository (e570c2e), with the input read
# through datadir.jl and the output named after the script, the commit and the host.
ENV["GKSwstype"] = "100"
using Plots, DelimitedFiles, LaTeXStrings
gr()
include(joinpath(@__DIR__, "..", "bench", "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const SOURCE = get(ENV, "SOURCE", "records")
SOURCE in ("records", "october") || error("SOURCE must be records or october")
const OCTOBER = get(ENV, "OCTOBER", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra"))
mkpath(IMAGES)

# the rows of reach_diagnostic as (operator, n, N, dmin)
input, R = if SOURCE == "records"
    inp = input_record("reach_diagnostic", "all")
    inp.file, [(r["operator"], parse(Int, r["n"]), parse(Int, r["N"]), parse(Int, r["dmin"])) for r in inp.rows]
else
    f = joinpath(OCTOBER, "reach", "reach_diagnostic.nighthawk.csv")
    data, header = readdlm(f, ','; header = true)
    col = Dict(h => i for (i, h) in enumerate(vec(header)))
    f, [(String(data[i, col["operator"]]), Int(data[i, col["n"]]), Int(data[i, col["N"]]),
         Int(data[i, col["dmin"]])) for i in axes(data, 1)]
end
println("# paper/$SCRIPT.jl on $HOST, CertifiedPseudospectra $(package_commit()), source $SOURCE, input $input")

order = ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200",
         "rdb200", "rdb800l", "rdb2048", "rdb5000", "kahan500",
         "hatano2000", "qh1484", "landau400", "grcar500", "olm1000"]
decfmt(x) = x >= 1 && x == round(x) ? string(Int(round(x))) : string(round(x, sigdigits = 2))
panels = Plots.Plot[]
for name in order
    rows = filter(r -> r[1] == name, R)
    n = rows[1][2]
    N = [r[3] for r in rows]; d = [r[4] for r in rows]
    keep = [N[i] <= n ÷ 2 && d[i] >= 1 for i in eachindex(N)]
    N, d = N[keep], d[keep]
    above = d .> N
    p = plot(; xscale = :log10, yscale = :log10, xformatter = decfmt, yformatter = decfmt,
        title = "$(replace(name, "_" => "\\_")), n = $n", titlefontsize = 9, legend = false,
        xlabel = L"N", ylabel = L"d_{\min}", guidefontsize = 9, tickfontsize = 7)
    lo, hi = 1, max(maximum(N), maximum(d))
    plot!(p, [lo, hi], [lo, hi]; color = :gray, linestyle = :dash)
    scatter!(p, N[.!above], d[.!above]; markersize = 2, markerstrokewidth = 0, color = :steelblue)
    scatter!(p, N[above], d[above]; markersize = 2, markerstrokewidth = 0, color = :firebrick)
    push!(panels, p)
end
plt = plot(panels...; layout = (3, 5), size = (1500, 900), left_margin = 5Plots.mm,
    bottom_margin = 5Plots.mm)
out = joinpath(IMAGES, "$SCRIPT.reach_necessary.$SOURCE.$(package_commit()).$HOST.pdf")
savefig(plt, out)
println("wrote ", out, "  sha256 ", file_sha256(out))

# the copies into the paper
if haskey(ENV, "PAPER")
    dest = ENV["PAPER"]
    isdir(dest) || error("PAPER=$dest is not a directory")
    copies = ["reach_necessary.pdf" => out]
    if SOURCE == "records"
        latest(prefix) = (fs = filter(f -> startswith(f, prefix) && endswith(f, ".$HOST.pdf"), readdir(IMAGES));
                          isempty(fs) ? error("no $prefix*.$HOST.pdf in $IMAGES") :
                          joinpath(IMAGES, fs[argmax([mtime(joinpath(IMAGES, f)) for f in fs])]))
        push!(copies, "map_davies200.pdf" => latest("paper_maps.map_davies200.N30."),
                      "map_rdb800l.pdf" => latest("paper_maps.map_rdb800l.N8."),
                      "map_bz_exp5.pdf" => latest("draw_bz_map.map_bz_exp5."))
    end
    for (name, src) in copies
        cp(src, joinpath(dest, name); force = true)
        println("copied ", basename(src), " to ", joinpath(dest, name))
    end
end
