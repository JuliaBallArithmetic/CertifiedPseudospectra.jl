# The decay figure of the numerics section: the normalised singular values s_i/s_1 of every
# operator of `bench/pseudospectra_ops.jl` against the index, coloured by the outcome the certified
# pipeline reached at the target of ten eigenvalues outside R, with the index dim Q marked on each
# curve; and beside it the Belousov-Zhabotinsky family at 2^12, whose noise size ξ is a smoothing
# parameter, so that it sweeps the regime in one parameter.
#
# Colour carries the outcome (four classes, not seventeen: the operator's identity is in the
# table, and a per-curve hue would be a cycled palette). Solid is a run that certified the exterior
# count, dashed one that did not. Five curves are labelled directly because they are named in the
# report; the rest are identified by the table.
#
# Inputs: the two `.jls` written by `bench/decay_table.jl` and `bench/bz/decay_bz.jl`.
#
#   julia --project=bench bench/decay_figure_paper.jl

using CairoMakie
using Printf
import Serialization

const DECAY = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra",
    "decay")
const FIGDIR = joinpath(@__DIR__, "figures")
const PAPERDIR = joinpath(homedir(), "Write", "KrylovPseudospectra", "figures")
mkpath(FIGDIR)
mkpath(PAPERDIR)

res = Serialization.deserialize(joinpath(DECAY, "decay.jls"))
bz = Serialization.deserialize(joinpath(DECAY, "bz_decay_k12.jls"))

# Okabe-Ito, four slots in fixed order; adjacent OKLab ΔE under the Machado protan/deutan
# simulation is 18.0, 11.2 and 16.0, and the one pair below the target (green against purple,
# 7.6 under deutan) is separated by the line style as well.
const COL = Dict(
    "closed" => RGBf(0 / 255, 114 / 255, 178 / 255),
    "discs not closed" => RGBf(0 / 255, 158 / 255, 115 / 255),
    "hypothesis fails" => RGBf(213 / 255, 94 / 255, 0 / 255),
    "region fails" => RGBf(204 / 255, 121 / 255, 167 / 255))
const STYLE = Dict("closed" => :solid, "discs not closed" => :solid,
    "hypothesis fails" => :dash, "region fails" => :dash)
const ORDER = ["closed", "discs not closed", "hypothesis fails", "region fails"]
const LEGEND = Dict("closed" => "closed (count and every isolation disc)",
    "discs not closed" => "exterior count certified, some disc open",
    "hypothesis fails" => "ḡ < R, hypothesis fails on |z| = R",
    "region fails" => "ḡ > R")

const INK = RGBf(0.15, 0.15, 0.14)
const MUTED = RGBf(0.42, 0.42, 0.40)
const GRID = RGBf(0.88, 0.88, 0.87)

# rdb5000 is plotted from the dense singular values; the GKL row is kept in the data and quoted in
# the report, but its tail is a lower bound and would draw a decay the operator does not have.
curves = [r for r in res if r.name != "rdb5000"]
const LABELLED = Dict("rdb200" => (:right, :top), "landau400" => (:right, :center),
    "qh1484" => (:right, :bottom), "olm1000" => (:left, :center),
    "orrsom200" => (:right, :center))
# curves are clipped at YFLOOR: below it the singular values are at the level of the numerical
# rank of the matrix and carry no information about the decay
const YFLOOR = 1e-18
shortname(s) = s == "rdb5000_dense" ? "rdb5000" : s

fig = Figure(size = (1040, 430), fontsize = 13, backgroundcolor = :white)

ax = Axis(fig[1, 1]; xscale = log10, yscale = log10, xlabel = "index i",
    ylabel = "s_i / s_1", xgridcolor = GRID, ygridcolor = GRID, xgridwidth = 0.8,
    ygridwidth = 0.8, xlabelcolor = INK, ylabelcolor = INK, xticklabelcolor = MUTED,
    yticklabelcolor = MUTED, spinewidth = 0.8, leftspinecolor = MUTED,
    bottomspinecolor = MUTED, rightspinevisible = false, topspinevisible = false,
    yticks = LogTicks(-16:2:0))

for r in curves
    s = r.svals ./ r.s1
    i = 1:length(s)
    pos = findall(>(YFLOOR), s)
    c = COL[r.outcome]
    lines!(ax, i[pos], s[pos]; color = c, linestyle = STYLE[r.outcome],
        linewidth = r.outcome == "closed" ? 2.6 : 1.8)
    j = min(r.k, length(s))
    if s[j] > YFLOOR
        scatter!(ax, [j], [s[j]]; color = c, markersize = 9, strokewidth = 1.6,
            strokecolor = :white)
    end
    nm = shortname(r.name)
    if haskey(LABELLED, nm)
        al, va = LABELLED[nm]
        dx = al === :left ? 1.3 : 1 / 1.3
        text!(ax, j * dx, s[j]; text = nm, align = (al, va), color = MUTED, fontsize = 11)
    end
end

ylims!(ax, YFLOOR / 2, 2.2)
xlims!(ax, 0.85, 6e4)

elems = [[LineElement(color = COL[o], linestyle = STYLE[o], linewidth = 2.2),
    MarkerElement(color = COL[o], marker = :circle, markersize = 9, strokewidth = 1.4,
        strokecolor = :white)] for o in ORDER]
axislegend(ax, elems, [LEGEND[o] for o in ORDER]; position = :lb, framevisible = false,
    labelcolor = INK, labelsize = 11, patchsize = (26, 12), rowgap = 1)

# --- the Belousov-Zhabotinsky family -------------------------------------------------------------
# ξ is ordinal, so the four curves take four steps of one hue, light (most noise) to dark (least).
const BZCOL = [RGBf(116 / 255, 173 / 255, 209 / 255), RGBf(69 / 255, 117 / 255, 180 / 255),
    RGBf(49 / 255, 54 / 255, 149 / 255), RGBf(8 / 255, 32 / 255, 91 / 255)]

ax2 = Axis(fig[1, 2]; xscale = log10, yscale = log10, xlabel = "index i",
    ylabel = "s_i", xgridcolor = GRID, ygridcolor = GRID, xgridwidth = 0.8,
    ygridwidth = 0.8, xlabelcolor = INK, ylabelcolor = INK, xticklabelcolor = MUTED,
    yticklabelcolor = MUTED, spinewidth = 0.8, leftspinecolor = MUTED,
    bottomspinecolor = MUTED, rightspinevisible = false, topspinevisible = false)

# absolute singular values here, not normalised: γ1, γ2 and ḡ are absolute, and ‖A‖ = s_1 itself
# rises from 1.67 to 21.3 across the family, so dividing by it would hide most of the movement
for (c, r) in zip(BZCOL, bz)
    s = r.svals
    lines!(ax2, 1:length(s), s; color = c, linewidth = 2.0)
    for j in (43, 401)
        scatter!(ax2, [j], [s[j]]; color = c, markersize = 9, strokewidth = 1.6,
            strokecolor = :white)
    end
end
ylims!(ax2, 3e-3, 40.0)
xlims!(ax2, 0.85, 1300)
axislegend(ax2, [LineElement(color = c, linewidth = 2.2) for c in BZCOL],
    [@sprintf("ξ = %.0e, l = %d cell%s", r.ξ, r.l, r.l == 1 ? "" : "s") for r in bz];
    position = :lb, framevisible = false, labelcolor = INK, labelsize = 11,
    patchsize = (26, 12), rowgap = 1)

Label(fig[1, 1, TopLeft()], "a", font = :bold, color = INK, padding = (0, 6, 4, 0),
    halign = :left)
Label(fig[1, 2, TopLeft()], "b", font = :bold, color = INK, padding = (0, 6, 4, 0),
    halign = :left)
colsize!(fig.layout, 1, Relative(0.56))

for ext in ("pdf", "png")
    p = joinpath(FIGDIR, "decay.$ext")
    save(p, fig; px_per_unit = ext == "png" ? 2 : 1)
    cp(p, joinpath(PAPERDIR, "decay.$ext"); force = true)
    println("wrote ", p, " and ", joinpath(PAPERDIR, "decay.$ext"))
end
