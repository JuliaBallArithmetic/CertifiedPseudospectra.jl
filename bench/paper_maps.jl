# Exterior pseudospectrum maps on the real operators, for the numerics section.
#
# For one operator, at a radius R and frame size ks given in the environment (a row certified by
# certify_feasible.jl, experiment 4): the frame of def:Q, one `certify_split` with the sweep of
# order 8, and then on a grid over a box containing |z| = R the certified lower bound on
# σ_min(A − zI) of thm:assembly with eq:farshort, σ11 by one verified SVD per point, grey where
# there is none. Over it: the circle |z| = R, the circle |z| = ḡ, the dense σ_min = ε contours for
# a few ε, and the eigenvalues.
#
# Every grid point is compared against the dense σ_min(A − zI) and the number of points at which
# the certified bound exceeds it is reported; that number must be zero.
#
# The radius and the frame size are those of the row of N=<N> with the cover passed in the latest
# record of certify_feasible.<name>.qr on this host (R=<radius> KS=<ks> override them, and the
# record says so). Written (datadir.jl):
#
#   data/paper_maps.<name>.N<N>.<commit>.<host>.tsv   one row: the radius, the frame, ḡ, ā, γ1, γ2,
#                                                     the grid, the counts of bounded points and of
#                                                     points where the bound exceeds the dense
#                                                     σ_min, the ratio to it, the times; the same for
#                                                     the zoom panel when there is one
#   data/paper_maps.<name>.N<N>.<commit>.<host>.jls   the grid itself (Serialization)
#   images/paper_maps.map_<name>.N<N>.<commit>.<host>.{pdf,png}
#
#   wrun N=30 ZOOMR=2 NGZ=300 JULIA_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 bench/paper_maps.jl name
#                                                       (wrun --cmd 'julia +1.12 --project=bench')
#
# with `name` a key of CONFIGS. A second argument `redraw` draws again from the latest serialised
# grid of that N, which is what a change to the contour levels needs.

using CertifiedPseudospectra
using CairoMakie
CairoMakie.activate!()        # headless: CairoMakie writes files and opens no window
using LinearAlgebra
using Printf
import Serialization

BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "1")))

include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
include(joinpath(@__DIR__, "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
foreach(mkpath, (DATA, IMAGES))

const INK = RGBf(0.15, 0.15, 0.14)
const MUTED = RGBf(0.42, 0.42, 0.40)
const NOBOUND = RGBAf(0.72, 0.72, 0.71, 1)   # grey: no certified bound at this point

"""
The radius and the frame size of the map of `name`: the row of N=`N` with the cover passed in the
latest record of certify_feasible.<name>.qr, unless R and KS are set; and where they came from.
"""
function radius_and_frame(name)
    N = parse(Int, get(ENV, "N", "0"))
    if haskey(ENV, "R") && haskey(ENV, "KS")
        return (; N, R = parse(Float64, ENV["R"]), ks = parse(Int, ENV["KS"]), source = "R and KS given")
    end
    N > 0 || error("paper_maps.jl: set N to a radius certified by certify_feasible.jl, or R and KS")
    inp = input_record("certify_feasible", "$(name).qr")
    row = only(filter(r -> r["N"] == string(N) && r["cover_ok"] == "true", inp.rows))
    return (; N, R = read_double(row["R"]), ks = parse(Int, row["ks"]), source = basename(inp.file))
end


# The configurations. `ng` is the number of grid points per side; `levels` the ε of the dense
# σ_min = ε contours, as fractions of ‖A‖.
#
# `zoom` is a box (xlo, xhi, ylo, yhi) for a second panel at the isolation discs, which on rdb200
# are of radius 2e-11 at their certified minimum and 0.26 to 0.47 at the largest radius the count
# still passes, against a box of half-width 36: invisible in the whole-plane panel.
const CONFIGS = Dict(
    "rdb200" => (; ng = 340, levels = [1e-3, 1e-2, 1e-1], discs = true,
        zoom = (-34.4, -28.0, -3.2, 3.2), ngz = 320),
    "airy200" => (; ng = 300, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "davies200" => (; ng = 300, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "grcar500" => (; ng = 280, levels = [1e-3, 1e-2, 1e-1], discs = false, zoom = nothing,
        ngz = 0),
    "kahan500" => (; ng = 240, levels = [1e-4, 1e-3, 1e-2], discs = false, zoom = nothing,
        ngz = 0),
    "convdiff_cheb200" => (; ng = 300, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "orrsom200" => (; ng = 300, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "landau400" => (; ng = 300, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "rdb800l" => (; ng = 200, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "nos3" => (; ng = 200, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "olm1000" => (; ng = 200, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "qh1484" => (; ng = 160, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "hatano2000" => (; ng = 160, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0),
    "rdb2048" => (; ng = 160, levels = [1e-3, 1e-2, 1e-1], discs = true, zoom = nothing,
        ngz = 0))

function build(name)
    o = ps_operator(name)
    op = LinOp(o.A)
    # the radius and the frame of a row certified by certify_feasible.jl; the far-block sweep is
    # of order 8 as there
    (; N, R, ks, source) = radius_and_frame(name)
    t_frame = @elapsed ((Q, _) = two_sided_frame(o.matvec, o.adjoint, o.n, R; ks, Leig = 200,
        Lsv = min(o.n, 2ks + 60), T = op.T))
    t_split = @elapsed (sc = certify_split(op, Q; order = 8, target = R, compression = :none))
    @printf("%s: R = %.6g, ks = %d (given), dim Q = %d, gbar = %.6g\n", name, R, ks, sc.k, sc.gbar)
    floor_at(z) = resolvent_floor(sc, z).floor
    return (; o, op, sc, floor_at, N, R, ks, source, t_frame, t_split,
        absl1 = maximum(abs, eigvals(Matrix(o.A))))
end

"The certified floor and the dense σ_min on the grid `xs × ys`."
function evaluate(floor_at, A, xs, ys)
    F = zeros(length(xs), length(ys))
    D = zeros(length(xs), length(ys))
    t_cert = @elapsed Threads.@threads for j in eachindex(ys)
        for i in eachindex(xs)
            F[i, j] = floor_at(xs[i] + im * ys[j])
        end
    end
    # `svdvals!` overwrites its argument, so the whole of `Aj` is refilled at every point and not
    # only the diagonal
    t_dense = @elapsed Threads.@threads for j in eachindex(ys)
        Aj = Matrix{ComplexF64}(undef, size(A))
        for i in eachindex(xs)
            z = xs[i] + im * ys[j]
            copyto!(Aj, A)
            @inbounds for d in 1:size(A, 1)
                Aj[d, d] -= z
            end
            D[i, j] = svdvals!(Aj)[end]
        end
    end
    return (; F, D, t_cert, t_dense)
end

function gridmap(b; ng)
    A = Matrix(b.o.A)
    ev = eigvals(A)
    half = max(1.15 * b.R, 1.08 * maximum(abs, ev))
    xs = collect(range(-half, half; length = ng))
    ys = copy(xs)
    e = evaluate(b.floor_at, A, xs, ys)
    return (; xs, ys, e.F, e.D, ev, half, e.t_cert, e.t_dense, A)
end

function run_one(name)
    cfg = CONFIGS[name]
    b = build(name)
    b === nothing && return nothing
    # ZOOM=xlo,xhi,ylo,yhi, or ZOOMR=c for the box [-cR, cR]², with NGZ, in the environment add or
    # replace the second panel
    if haskey(ENV, "ZOOM")
        zb = Tuple(parse.(Float64, split(ENV["ZOOM"], ",")))
        cfg = merge(cfg, (; zoom = zb, ngz = parse(Int, get(ENV, "NGZ", "300"))))
    elseif haskey(ENV, "ZOOMR")
        c = parse(Float64, ENV["ZOOMR"]) * b.R
        cfg = merge(cfg, (; zoom = (-c, c, -c, c), ngz = parse(Int, get(ENV, "NGZ", "300"))))
    end
    g = gridmap(b; cfg.ng)
    sc = b.sc
    @printf("%s: n = %d, dim Q = %d, R = %.6g, ḡ = %.6g at order %d, γ1γ2 = %.4g, frame %.1f s, split %.1f s\n",
        name, sc.n, sc.k, b.R, sc.gbar, sc.far === nothing ? -1 : sc.far.m,
        sc.γ1 * sc.γ2, b.t_frame, b.t_split)
    @printf("   grid %d × %d over [%.4g, %.4g]², certified %.1f s, dense %.1f s\n",
        cfg.ng, cfg.ng, -g.half, g.half, g.t_cert, g.t_dense)

    # soundness: the certified bound must never exceed the dense σ_min
    bounded = g.F .> 0
    nb = count(bounded)
    strict = count(i -> bounded[i] && g.F[i] > g.D[i], eachindex(g.F))
    tol = 1e-10 * sc.abar
    loose = count(i -> bounded[i] && g.F[i] > g.D[i] + tol, eachindex(g.F))
    ratio = [g.F[i] / g.D[i] for i in eachindex(g.F) if bounded[i]]
    @printf("   bounded at %d of %d points (%.3f); bound > dense σ_min at %d points strictly, ",
        nb, length(g.F), nb / length(g.F), strict)
    @printf("%d beyond %.3g; bound/σ_min min %.4f median %.4f max %.4f\n", loose, tol,
        isempty(ratio) ? NaN : minimum(ratio),
        isempty(ratio) ? NaN : sort(ratio)[cld(length(ratio), 2)],
        isempty(ratio) ? NaN : maximum(ratio))

    discs = NamedTuple[]
    cnt = -1
    # the zoom panel at the discs
    z = nothing
    if cfg.zoom !== nothing
        xlo, xhi, ylo, yhi = cfg.zoom
        nzy = max(40, round(Int, cfg.ngz * (yhi - ylo) / (xhi - xlo)))
        zxs = collect(range(xlo, xhi; length = cfg.ngz))
        zys = collect(range(ylo, yhi; length = nzy))
        e = evaluate(b.floor_at, g.A, zxs, zys)
        zb = e.F .> 0
        zstrict = count(i -> zb[i] && e.F[i] > e.D[i], eachindex(e.F))
        zloose = count(i -> zb[i] && e.F[i] > e.D[i] + tol, eachindex(e.F))
        z = (; xs = zxs, ys = zys, e.F, e.D, nb = count(zb), strict = zstrict, loose = zloose,
            e.t_cert, e.t_dense)
        @printf("   zoom %d × %d over [%.4g, %.4g] × [%.4g, %.4g]: bounded at %d of %d, ",
            cfg.ngz, nzy, xlo, xhi, ylo, yhi, z.nb, length(e.F))
        @printf("bound > dense σ_min at %d points (%.1f s + %.1f s)\n", zstrict, e.t_cert,
            e.t_dense)
    end

    res = (; name, n = sc.n, k = sc.k, N = b.N, R = b.R, ks = b.ks, gbar = sc.gbar, abar = sc.abar,
        γ1 = sc.γ1, γ2 = sc.γ2, ng = cfg.ng, half = g.half, xs = g.xs, ys = g.ys, F = g.F, D = g.D,
        ev = g.ev, nb, strict, loose, tol, t_cert = g.t_cert, t_dense = g.t_dense,
        t_frame = b.t_frame, t_split = b.t_split, discs, count = cnt, levels = cfg.levels, z)
    rec = start_record(SCRIPT, "$(name).N$(b.N)", ["operator", "n", "N", "R", "ks", "dimQ", "gbar",
        "abar", "gamma1", "gamma2", "ng", "half", "bounded", "points", "strict", "loose", "tol",
        "ratio_min", "ratio_median", "ratio_max", "t_frame", "t_split", "t_cert", "t_dense",
        "zoom", "zoom_bounded", "zoom_points", "zoom_strict", "zoom_loose", "zoom_t_cert",
        "zoom_t_dense", "grid"]; operator = name, N = b.N, R = b.R, KS = b.ks, source = b.source,
        order = 8, ng = cfg.ng, zoom = z === nothing ? "" : join(cfg.zoom, ","), ngz = cfg.ngz)
    grid = replace(rec.file, r"\.tsv$" => ".jls")
    Serialization.serialize(grid, res)
    med = isempty(ratio) ? NaN : sort(ratio)[cld(length(ratio), 2)]
    append_row(rec, Any[name, sc.n, b.N, b.R, b.ks, sc.k, sc.gbar, sc.abar, sc.γ1, sc.γ2, cfg.ng,
        g.half, nb, length(g.F), strict, loose, tol, isempty(ratio) ? NaN : minimum(ratio), med,
        isempty(ratio) ? NaN : maximum(ratio), round(b.t_frame; digits = 2), round(b.t_split; digits = 2),
        round(g.t_cert; digits = 2), round(g.t_dense; digits = 2),
        z === nothing ? "" : join(cfg.zoom, ","), z === nothing ? "" : z.nb,
        z === nothing ? "" : length(z.F), z === nothing ? "" : z.strict, z === nothing ? "" : z.loose,
        z === nothing ? "" : round(z.t_cert; digits = 2), z === nothing ? "" : round(z.t_dense; digits = 2),
        basename(grid)])
    println("   record ", rec.file)
    return merge(res, (; stem = replace(basename(rec.file), r"\.tsv$" => "")))
end

const DISCCOL = RGBf(1.0, 0.85, 0.0)
const EVCOL = RGBf(0.85, 0.15, 0.1)

newaxis(fig, pos) = Axis(fig[pos...]; xlabel = "Re z", ylabel = "Im z", aspect = DataAspect(),
    xlabelcolor = INK, ylabelcolor = INK, xticklabelcolor = MUTED, yticklabelcolor = MUTED,
    spinewidth = 0.8, leftspinecolor = MUTED, bottomspinecolor = MUTED,
    rightspinecolor = MUTED, topspinecolor = MUTED, xgridvisible = false, ygridvisible = false)

function panel!(ax, xs, ys, F, D, r, cr, levs; rings = true, discs = NamedTuple[])
    L = [f > 0 ? log10(f) : NaN for f in F]
    hm = heatmap!(ax, xs, ys, L; colormap = :viridis, colorrange = cr, nan_color = NOBOUND)
    contour!(ax, xs, ys, D; levels = levs, color = (:black, 0.85), linewidth = 1.2)
    θ = range(0, 2π; length = 600)
    if rings
        lines!(ax, r.R .* cos.(θ), r.R .* sin.(θ); color = :white, linewidth = 2.0)
        lines!(ax, r.gbar .* cos.(θ), r.gbar .* sin.(θ); color = :white, linewidth = 1.6,
            linestyle = :dash)
    else
        lines!(ax, r.R .* cos.(θ), r.R .* sin.(θ); color = :white, linewidth = 2.0)
    end
    scatter!(ax, real.(r.ev), imag.(r.ev); marker = :xcross, color = EVCOL, markersize = 7,
        strokewidth = 0)
    for d in discs
        lines!(ax, real(d.center) .+ d.rmax .* cos.(θ), imag(d.center) .+ d.rmax .* sin.(θ);
            color = DISCCOL, linewidth = 1.8)
    end
    return hm
end

function draw(r)
    fin = filter(isfinite, [f > 0 ? log10(f) : NaN for f in r.F])
    cr = isempty(fin) ? (0.0, 1.0) : (minimum(fin), maximum(fin))
    levs = sort(r.levels .* r.abar)
    haszoom = r.z !== nothing
    fig = Figure(size = haszoom ? (1180, 470) : (620, 540), fontsize = 13,
        backgroundcolor = :white)
    ax = newaxis(fig, (1, 1))
    hm = panel!(ax, r.xs, r.ys, r.F, r.D, r, cr, levs)
    xlims!(ax, -r.half, r.half)
    ylims!(ax, -r.half, r.half)
    if haszoom
        # each panel has its own colour scale and its own contour levels: the zoom's floor lives on a
        # scale the whole plane drowns, and its levels are the decades of its own dense σ_min
        Label(fig[1, 1, TopLeft()], "a", font = :bold, color = INK, padding = (0, 6, 4, 0))
        Colorbar(fig[1, 2], hm; label = "log₁₀ of the certified lower bound on σ_min(A − zI)",
            labelcolor = INK, ticklabelcolor = MUTED, labelsize = 12, ticklabelsize = 11)
        fin2 = filter(isfinite, [f > 0 ? log10(f) : NaN for f in r.z.F])
        cr2 = isempty(fin2) ? (0.0, 1.0) : (minimum(fin2), maximum(fin2))
        dpos = filter(>(0), vec(r.z.D))
        dlo, dhi = log10(max(minimum(dpos), maximum(dpos) * 1e-12)), log10(maximum(dpos))
        dec = collect(ceil(Int, dlo):floor(Int, dhi))
        length(dec) > 4 && (dec = dec[round.(Int, range(1, length(dec); length = 4))])
        levs2 = 10.0 .^ dec
        ax2 = newaxis(fig, (1, 3))
        hm2 = panel!(ax2, r.z.xs, r.z.ys, r.z.F, r.z.D, r, cr2, levs2; discs = r.discs)
        xlims!(ax2, r.z.xs[1], r.z.xs[end])
        ylims!(ax2, r.z.ys[1], r.z.ys[end])
        Label(fig[1, 3, TopLeft()], "b", font = :bold, color = INK, padding = (0, 6, 4, 0))
        Colorbar(fig[1, 4], hm2; label = "log₁₀ of the certified lower bound on σ_min(A − zI)",
            labelcolor = INK, ticklabelcolor = MUTED, labelsize = 12, ticklabelsize = 11)
        println("   zoom contour levels ", join((@sprintf("%.4g", l) for l in levs2), ", "))
    else
        Colorbar(fig[1, 2], hm; label = "log₁₀ of the certified lower bound on σ_min(A − zI)",
            labelcolor = INK, ticklabelcolor = MUTED, labelsize = 12, ticklabelsize = 11)
    end
    # images/paper_maps.map_<name>.N<N>.<commit>.<host>: the stem of the record, with map_
    stem = replace(r.stem, "$SCRIPT.$(r.name)." => "$SCRIPT.map_$(r.name).")
    for ext in ("pdf", "png")
        save(joinpath(IMAGES, "$stem.$ext"), fig; px_per_unit = ext == "png" ? 2 : 1)
    end
    println("   wrote ", joinpath(IMAGES, "$stem.pdf"), " (levels ",
        join((@sprintf("%.4g", l) for l in levs), ", "), ")")
end

# the operators the planner finds a point for; grcar500 and kahan500 are in CONFIGS but declined,
# and a map of a radius the method refuses to choose would say nothing
names = isempty(ARGS) ? ["rdb200", "rdb800l", "rdb2048", "nos3", "olm1000", "qh1484", "grcar500",
    "kahan500", "davies200", "airy200", "orrsom200", "landau400", "hatano2000",
    "convdiff_cheb200"] : split(ARGS[1], ',')
redraw = length(ARGS) >= 2 && ARGS[2] == "redraw"
@info "threads" julia = Threads.nthreads() blas = BLAS.get_num_threads()
for nm in names
    name = String(nm)
    # `redraw` draws again from the serialised grid, which is what a change to the contour levels
    # needs; nothing is recomputed and the levels come from CONFIGS.
    r = if redraw
        rec = latest_record(DATA, "$SCRIPT.$(name).N$(get(ENV, "N", "0"))")
        merge(Serialization.deserialize(replace(rec, r"\.tsv$" => ".jls")),
            (; levels = CONFIGS[name].levels, stem = replace(basename(rec), r"\.tsv$" => "")))
    else
        run_one(name)
    end
    # the planner declines an operator no frame of the sizes it will try can reach; there is no
    # radius to draw a map at, and the reason has already been printed by `build`
    r === nothing && continue
    draw(r)
    flush(stdout)
end
