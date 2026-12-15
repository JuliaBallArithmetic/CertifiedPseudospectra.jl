# Lower bounds on σ_min(Ĝ − zI) for a compression Ĝ, compared at the points of a circle: the
# remark rem:vbdcond of Section 3.2 of the paper, and the provenance of its last sentence.
#
#   svd        Theorem thm:svdbox, `svdbox(Ĝ − zI)`, what the method uses; the reference.
#   vbd_rump   the block bound from the verified block diagonalisation of Rump (2022a),
#              `sigma_min_floor(block_resolvent_floor(verifyeigall(Ĝ)), z)`.
#   vbd_miy    the same bound from `miyajima2014a_schurnewton(Ĝ)` (Miyajima 2014a).
#   henrici    Henrici (1962) Theorem 3 on T − zI, `henrici_inverse_two_norm_bound`.
#   tri_inv    the comparison-matrix bound on T − zI, `triangular_inverse_two_norm_bound`.
#   ro2024     Rump-Oishi (2024) Theorem 1.3 on T − zI, `rump_oishi_2024_triangular_bound`,
#              at the block size m = k − 1, the best one in the smoke tests.
#   oishi2023  Oishi (2023) Theorem 1 on T − zI, `oishi_2023_sigma_min_bound`, at m = k − 1.
#   *_best     the same two at the best block size m = 1, …, k − 1 for each z; their time per z is
#              that of the search over m and is not a cost of the bound.
#
# T and Z are the complex Schur factors of Ĝ in floating point, from
# `CertifScripts.compute_schur_and_error`, which bounds errF ≥ ‖Z*Z − I‖₂ and errT ≥ ‖ZTZ* − Ĝ‖₂;
# each bound on ‖(T − zI)⁻¹‖₂ is carried to Ĝ by `CertifScripts.schur_to_original_resolvent_defects`
# and the lower bound on σ_min(Ĝ − zI) is its reciprocal. T − zI is complex, whatever the Schur
# form, since z is: the two Oishi routines are run on complex matrices (rem:vbdcond notes that the
# two theorems are stated for real ones).
#
# Every route is run on the same matrix Ĝ, the midpoint of the ball compression, with radius zero;
# the largest radius of the saved ball is recorded beside it.
#
# Two sets of matrices (first argument):
#
#   raw      the k × k matrices of the run of 29 September 2026 (BallArithmetic,
#            benchmarks/resolvent_routes.jl, commit d4b2e43): grcar, randn, triangular, symmetric
#            at k = 16, 32, 64, the same seeds, on the circle |z| = 1.2‖Ĝ‖₂.
#   frames   the compressions G11 saved by certify_feasible.jl (and by
#            effective_frame.jl for grcar500, which has no certify_feasible frame, and kahan500,
#            none of whose certify_feasible frames passed the cover) in PSOUT/reach/frames: for each operator the frames with k nearest
#            16 and 64, on the circle |z| = R of the frame.
#
# NZ points z_j = r exp(2πij/NZ) (default 64). Output, in PSOUT/sigma11_bounds:
#   data/sigma11_bounds.<set>.<host>.tsv          one row per matrix, z and route
#   data/sigma11_bounds.<set>.cases.<host>.tsv    one row per matrix: k, r, κ, ‖M − Λ‖, ν, errF, errT
#   data/sigma11_bounds.<set>.timing.<host>.tsv   one row per matrix and route: precompute, per z
#   logs/sigma11_bounds.<set>.<host>.log          provenance, the summary, the wall time
#
#   JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia +1.12 --project=bench bench/sigma11_bounds.jl raw|frames
using CertifiedPseudospectra, BallArithmetic, LinearAlgebra, Random, Printf, JLD2, TOML
using CertifiedPseudospectra: CertifScripts
include(joinpath(@__DIR__, "matrices.jl"))
include(joinpath(@__DIR__, "datadir.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "1")))

const SCRIPT = splitext(basename(@__FILE__))[1]
const HOST = readchomp(`hostname -s`)
const SET = length(ARGS) >= 1 ? ARGS[1] : "raw"
const NZ = parse(Int, get(ENV, "NZ", "64"))
const OUT = joinpath(PSOUT, "sigma11_bounds")
const ROUTES = ("svd", "vbd_rump", "vbd_miy", "henrici", "tri_inv", "ro2024", "oishi2023",
    "ro2024_best", "oishi2023_best")
const TRI_ROUTES = ("henrici", "tri_inv", "ro2024", "oishi2023", "ro2024_best", "oishi2023_best")

# ------------------------------------------------------------------------------------------------
# the matrices

function raw_cases()
    cases = Tuple{String, Matrix{ComplexF64}, Float64, Float64}[]
    for k in (16, 32, 64)
        rng = MersenneTwister(2026)                 # as in resolvent_routes.jl, reseeded per k
        fams = ("grcar" => grcar(k, 3), "randn" => randn(rng, k, k),
            "triangular" => triu(randn(rng, k, k), 1) + Diagonal(randn(rng, k)),
            "symmetric" => (x -> (x + x') / 2)(randn(rng, k, k)))
        for (fam, M) in fams
            push!(cases, ("$(fam)_k$(k)", ComplexF64.(M), 1.2 * opnorm(M, 2), 0.0))
        end
    end
    return cases
end

const FRAME_OPS = (("grcar500", "effective_frame"), ("airy200", "certify_feasible"),
    ("davies200", "certify_feasible"), ("orrsom200", "certify_feasible"),
    ("kahan500", "effective_frame"), ("nos3", "certify_feasible"))

function frame_cases()
    dir = joinpath(PSOUT, "reach", "frames")
    cases = Tuple{String, Matrix{ComplexF64}, Float64, Float64}[]
    for (op, script) in FRAME_OPS
        files = filter(f -> startswith(f, "$script.$op.qr.N") && endswith(f, ".jld2"),
            readdir(dir))
        info = map(files) do f
            jldopen(joinpath(dir, f)) do d
                ok = script == "certify_feasible" ? d["cover/ok"] === true : true
                (f, size(d["G11/mid"], 1), ok)
            end
        end
        info = filter(x -> x[3], info)
        isempty(info) && (@warn "no frame for $op"; continue)
        for ktarget in (16, 64)
            f, k, _ = info[argmin([(abs(x[2] - ktarget), x[2]) for x in info])]
            any(c -> c[1] == "$(op)_$(f)", cases) && continue
            jldopen(joinpath(dir, f)) do d
                push!(cases, ("$(op)_$(f)", Matrix{ComplexF64}(d["G11/mid"]), Float64(d["meta/R"]),
                    maximum(d["G11/rad"])))
            end
        end
    end
    return cases
end

# ------------------------------------------------------------------------------------------------
# the routes; each precompute returns a closure z -> lower bound of σ_min(Ĝ − zI)

lo(s) = sub_down(mid(s), rad(s))

pre_svd(G) = z -> max(0.0, lo(svdbox(G - Ball(ComplexF64(z), 0.0) * I)[end]))

function pre_vbd(G, which)
    f = which === :rump ? block_resolvent_floor(verifyeigall(G)) :
        block_resolvent_floor(miyajima2014a_schurnewton(G))
    return (z -> sigma_min_floor(f, z)), f.kappa, f.slack
end

function pre_schur(G)
    S, errF, errT, _, _ = CertifScripts.compute_schur_and_error(G)
    T = BallMatrix(Matrix{ComplexF64}(S.T))
    nu = upper_bound_L2_opnorm(BallMatrix(triu(Matrix{ComplexF64}(S.T), 1)))
    return T, Float64(errF), Float64(errT), Float64(nu)
end

# T − zI as a ball matrix: only the diagonal changes, and the balls below it stay the point zero
function shifted(T::BallMatrix, z)
    C, R = copy(mid(T)), copy(rad(T))
    for i in axes(C, 1)
        b = Ball(C[i, i], R[i, i]) - Ball(ComplexF64(z), 0.0)
        C[i, i], R[i, i] = mid(b), rad(b)
    end
    return BallMatrix(C, R)
end

function floor_from_T(RT, errF, errT, z)
    (isfinite(RT) && RT > 0) || return 0.0
    RG = CertifScripts.schur_to_original_resolvent_defects(RT, errF, errT; zmax = abs_up(z))
    return isfinite(RG) ? div_down(1.0, RG) : 0.0
end

ro(U, m) = rump_oishi_2024_triangular_bound(U, m)
oishi(U, m) = oishi_2023_sigma_min_bound(U, m).G_inv_upper
best_ro(U) = minimum(m -> ro(U, m), 1:(size(U, 1) - 1))
best_oishi(U) = minimum(m -> oishi(U, m), 1:(size(U, 1) - 1))

tri_route(bound, T, errF, errT) = z -> floor_from_T(bound(shifted(T, z)), errF, errT, z)

# ------------------------------------------------------------------------------------------------

function provenance()
    git(dir) = try
        c = readchomp(`git -C $dir rev-parse --short HEAD`)
        isempty(readchomp(`git -C $dir status --porcelain --untracked-files=no`)) ? c :
        c * "+dirty"
    catch
        ""
    end
    man = TOML.parsefile(joinpath(@__DIR__, "Manifest.toml"))
    ba = man["deps"]["BallArithmetic"][1]
    return ["script\tbench/$SCRIPT.jl",
        "certifiedpseudospectra_commit\t$(git(@__DIR__))",
        "ballarithmetic\t$(pkgversion(BallArithmetic)) " *
        join(("$k=$(ba[k])" for k in ("repo-url", "repo-rev", "git-tree-sha1") if haskey(ba, k)),
            " "),
        "host\t$HOST", "julia\t$(VERSION)", "julia_threads\t$(Threads.nthreads())",
        "blas_threads\t$(BLAS.get_num_threads())", "set\t$SET", "nz\t$NZ",
        "date\t$(Libc.strftime("%Y-%m-%dT%H:%M:%S", time()))"]
end

function main()
    t0 = time()
    mkpath(joinpath(OUT, "data"))
    mkpath(joinpath(OUT, "logs"))
    cases = SET == "raw" ? raw_cases() : SET == "frames" ? frame_cases() :
            error("set must be raw or frames")
    tag = "$SCRIPT.$SET"
    flog = open(joinpath(OUT, "logs", "$tag.$HOST.log"), "w")
    say(s) = (println(s); println(flog, s); flush(flog))
    foreach(say, provenance())
    fz = open(joinpath(OUT, "data", "$tag.$HOST.tsv"), "w")
    fc = open(joinpath(OUT, "data", "$tag.cases.$HOST.tsv"), "w")
    ft = open(joinpath(OUT, "data", "$tag.timing.$HOST.tsv"), "w")
    println(fz, "case\tk\tj\tre_z\tim_z\troute\tlower\tratio_to_svd\tsigma_min_float")
    println(fc, "case\tk\tr\tmax_rad_G11\tnorm_G\tkappa_rump\tslack_rump\tkappa_miy\tslack_miy\t" *
                "nu_schur\terrF\terrT")
    println(ft, "case\tk\troute\tprecompute_s\tper_z_s")
    for (name, M, r, maxrad) in cases
        k = size(M, 1)
        G = BallMatrix(ComplexF64.(M))
        zs = [r * cis(2π * j / NZ) for j in 0:(NZ - 1)]
        sfl = [minimum(svdvals(ComplexF64.(M) - z * I)) for z in zs]
        evals = Dict{String, Any}()
        timing = Dict{String, Tuple{Float64, Float64}}()
        kap = Dict{Symbol, Tuple{Float64, Float64}}()
        tpre = @elapsed (T, errF, errT, nu) = pre_schur(G)
        for route in ROUTES
            t = @elapsed f = try
                if route == "svd"
                    pre_svd(G)
                elseif route in ("vbd_rump", "vbd_miy")
                    w = route == "vbd_rump" ? :rump : :miy
                    g, κ, sl = pre_vbd(G, w)
                    kap[w] = (κ, sl)
                    g
                elseif route == "henrici"
                    tri_route(henrici_inverse_two_norm_bound, T, errF, errT)
                elseif route == "tri_inv"
                    tri_route(triangular_inverse_two_norm_bound, T, errF, errT)
                elseif route == "ro2024"
                    tri_route(U -> ro(U, k - 1), T, errF, errT)
                elseif route == "oishi2023"
                    tri_route(U -> oishi(U, k - 1), T, errF, errT)
                elseif route == "ro2024_best"
                    tri_route(best_ro, T, errF, errT)
                else
                    tri_route(best_oishi, T, errF, errT)
                end
            catch e
                @warn "$name $route precompute failed" exception = e
                nothing
            end
            route in TRI_ROUTES && (t += tpre)
            f === nothing && continue
            f(zs[1])                                         # compiled before it is timed
            vals = zeros(NZ)
            tz = @elapsed for j in 1:NZ
                vals[j] = try
                    f(zs[j])
                catch e
                    @warn "$name $route failed at z = $(zs[j])" exception = e
                    0.0
                end
            end
            evals[route] = vals
            timing[route] = (t, tz / NZ)
        end
        ref = get(evals, "svd", fill(NaN, NZ))
        for route in ROUTES
            haskey(evals, route) || continue
            for j in 1:NZ
                v = evals[route][j]
                @printf(fz, "%s\t%d\t%d\t%.17g\t%.17g\t%s\t%.17g\t%.17g\t%.17g\n", name, k, j - 1,
                    real(zs[j]), imag(zs[j]), route, v, v / ref[j], sfl[j])
            end
            @printf(ft, "%s\t%d\t%s\t%.6g\t%.6g\n", name, k, route, timing[route]...)
        end
        kr, km = get(kap, :rump, (NaN, NaN)), get(kap, :miy, (NaN, NaN))
        @printf(fc, "%s\t%d\t%.17g\t%.3g\t%.17g\t%.6g\t%.6g\t%.6g\t%.6g\t%.6g\t%.3g\t%.3g\n",
            name, k, r, maxrad, opnorm(M, 2), kr..., km..., nu, errF, errT)
        foreach(io -> flush(io), (fz, fc, ft))
        say(@sprintf("\n%s  k = %d  r = %.4g  κ_rump = %.3g  κ_miy = %.3g  ν = %.3g", name, k, r,
            kr[1], km[1], nu))
        say(@sprintf("  %-10s %12s %12s %12s %12s", "route", "min ratio", "median ratio",
            "precompute", "per z"))
        for route in ROUTES
            haskey(evals, route) || (say(@sprintf("  %-10s failed", route)); continue)
            q = sort(evals[route] ./ ref)
            say(@sprintf("  %-10s %12.3g %12.3g %12.3g %12.3g", route, q[1], q[(NZ + 1) ÷ 2],
                timing[route]...))
        end
    end
    say(@sprintf("\nwall time\t%.1f s", time() - t0))
    foreach(close, (fz, fc, ft, flog))
end

main()
