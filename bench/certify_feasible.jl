# Experiment 3 of the numerics: the certificate, run in full where experiment 2 found ḡ < R.
#
# For every radius at which experiment 2 (the latest record of effective_frame.<op>.<method> on this
# host, and of each of its tags) found a frame with ḡ < R, frames of def:Q at that R are certified (certify_split, compression =
# :full, far-block sweep of order 8) and the hypothesis of prop:count checked on the whole circle
# |z| = R. The search over ks starts at experiment 2's ks0, grows by factors of 2 up to
# ksmax = (n÷2 - N)÷2 until the cover completes, and bisects between the last failure and the first
# success; as in experiment 2, nothing makes the outcome monotone in ks, so what is reported is a
# transition the search found, with the outcome at ks0 alongside. The cover is count_exterior: σ11 by one verified SVD per point
# (method = :svd), σ22 = |z| - ḡ, 64 initial arcs, bisected with no practical cap (maxdepth = 64,
# past the floating-point resolution of the angle), so that a failed cover is one at which the
# hypothesis fails at a sample point (reason :point_fails) or an arc cannot be split further
# (:not_refinable), never a spent budget (rem:cover). No isolation discs. Recorded: the cover's outcome and floor, the certified count against N, and for
# n <= 2048 the least dense σ_min(A - zI) over 64 points of the circle.
#
# On the larger operators the radii can be sampled and sharded as in experiment 2: NSAMPLE=m keeps
# every feasible radius with N <= 16 and m more spread geometrically up to the largest; SHARD=i/S
# keeps every S-th of those starting at the i-th. The output file is tagged accordingly.
#
# Record (datadir.jl): data/certify_feasible.<op>.<method>[<tag>].<commit>.<host>.tsv, one row per
# radius, every float written in full; its header names the effective_frame records it read. ḡ,
# γ1, γ2 are certified upper bounds, `floor`, `min_sigma11`, `min_sigma22` certified lower bounds,
# `dense_min_sigma` floating point. A radius on record at this commit is not computed again.
# The frame reported at each radius is saved with save_certificate.jl to
# data/frames/certify_feasible.<op>.<method>.N<N>.<commit>.<host>.jld2. With REPLAY=1 the search is
# skipped: the radii and ks are read back from the latest record of this script with the same tag
# and only the frame reported there is rebuilt, certified and saved, the numbers going to the
# record tagged .replay. With RERUN=N1,N2,... the full search is run again at those radii only (no
# sampling or sharding), for the radii where a replay did not reproduce the frame, to the record
# tagged .rerun; its frames replace those of the replay.
#
#   wrun JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 bench/certify_feasible.jl names [method]
#                                                       (wrun --cmd 'julia +1.12 --project=bench')
using LinearAlgebra, Printf
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
include(joinpath(@__DIR__, "datadir.jl"))
include(joinpath(@__DIR__, "save_certificate.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", string(BLAS.get_num_threads()))))

const SCRIPT = splitext(basename(@__FILE__))[1]
names = split(ARGS[1], ",")
method = length(ARGS) >= 2 ? Symbol(ARGS[2]) : :qr
DENSE_MAX = 2048
NSAMPLE = parse(Int, get(ENV, "NSAMPLE", "0"))
SHARD = get(ENV, "SHARD", "")
shard_i, shard_S = isempty(SHARD) ? (0, 1) : parse.(Int, split(SHARD, "/"))
tag = (NSAMPLE > 0 ? ".sampled" : "") * (shard_S > 1 ? ".s$(shard_i)of$(shard_S)" : "")
REPLAY = get(ENV, "REPLAY", "0") == "1"
RERUN = haskey(ENV, "RERUN") ? Set(parse.(Int, split(ENV["RERUN"], ","))) : nothing

function evaluate(o, op, A, n, R, ks, method)
    tf = @elapsed ((Q, _) = two_sided_frame(o.matvec, o.adjoint, n, R; ks, Leig = 200,
        Lsv = min(n, 2max(ks, 1) + 60), T = op.T, method))
    tc = @elapsed (sc = certify_split(op, Q; order = 8, target = R, compression = :full))
    tv = @elapsed ((cnt, cok, e) = count_exterior(sc, R; nθ = 64, maxdepth = 64, method = :svd))
    return (; ks, d = sc.k, gbar = sc.gbar, γ1 = sc.γ1, γ2 = sc.γ2, ok = e.ok && e.region_ok,
        e, cnt, cok, sc, t = tf + tc + tv)
end

for nm in names
    name = String(nm)
    inputs = input_records("effective_frame", "$(name).$(method)")
    rows = [r for f in inputs for r in f.rows if r["status"] == "found"]
    sort!(unique!(r -> r["N"], rows); by = r -> parse(Int, r["N"]))
    config = "$(name).$(method)$(tag)"
    if REPLAY
        prev = input_record(SCRIPT, config)
        inputs = [prev]
        rows = [r for r in prev.rows if !isempty(r["ks"])]
    elseif NSAMPLE > 0
        low = [r for r in rows if parse(Int, r["N"]) <= 16]
        high = [r for r in rows if parse(Int, r["N"]) > 16]
        pick = isempty(high) ? eltype(rows)[] : unique(high[clamp.(round.(Int, exp.(range(0,
            log(length(high)); length = NSAMPLE))), 1, length(high))])
        rows = vcat(low, pick)
    end
    if RERUN !== nothing
        rows = [r for f in inputs for r in f.rows if r["status"] == "found" && parse(Int, r["N"]) in RERUN]
        sort!(unique!(r -> r["N"], rows); by = r -> parse(Int, r["N"]))
    elseif !REPLAY
        rows = rows[(shard_i + 1):shard_S:end]
    end
    o = ps_operator(name)
    op = LinOp(o.A)
    A = Matrix(o.A)
    n = size(A, 1)
    suffix = RERUN !== nothing ? ".rerun" : REPLAY ? ".replay" : ""
    rec = start_record(SCRIPT, "$(name).$(method)$(RERUN !== nothing ? "" : tag)$(suffix)",
        ["operator", "n", "method", "N", "R", "ks0", "reason0", "ks", "dimQ", "gbar", "gamma1", "gamma2",
         "cover_ok", "reason", "floor", "min_sigma11", "min_sigma22", "nevals", "count", "count_ok",
         "count_valid", "dense_min_sigma", "nframes", "t", "error", "frame"];
        operator = name, method, NSAMPLE, SHARD, REPLAY, RERUN = RERUN === nothing ? "" : join(sort!(collect(RERUN)), ","),
        order = 8, Leig = 200, compression = "full", ntheta = 64, maxdepth = 64,
        inputs = join(basename.(getfield.(inputs, :file)), ","))
    done = Set(first.(recorded_keys(rec.file, "N")))
    for r in rows
        N = parse(Int, r["N"])
        R = parse(Float64, r["R"])
        ks0 = parse(Int, REPLAY ? r["ks0"] : r["ks"])
        ksmax = (n ÷ 2 - N) ÷ 2
        string(N) in done && continue
        row = try
            cache = Dict{Int, Any}()
            f(ks) = get!(() -> evaluate(o, op, A, n, R, ks, method), cache, ks)
            r0 = REPLAY ? (; e = (; reason = Symbol(r["reason0"]))) : f(ks0)
            best = nothing
            if REPLAY
                best = f(parse(Int, r["ks"]))
            elseif r0.ok
                best = r0
            else
                lo, hi = ks0, ks0
                while !f(hi).ok && hi < ksmax
                    lo = hi
                    hi = min(max(2hi, hi + 1), ksmax)
                end
                if f(hi).ok
                    while hi - lo > 1
                        mid = (lo + hi) ÷ 2
                        f(mid).ok ? (hi = mid) : (lo = mid)
                    end
                    best = f(hi)
                else
                    best = f(hi)
                end
            end
            b = best
            framefile = basename(save_certificate(joinpath(FRAMES,
                "certify_feasible.$(name).$(method).N$(N).$(package_commit()).$(HOST).jld2"),
                b.sc, op; R, chk = b.e, script = "bench/certify_feasible.jl", operator = name, N,
                ks = b.ks, method, count = b.cnt, count_valid = b.cok, record = basename(rec.file)))
            dmin = NaN
            if n <= DENSE_MAX
                dmin = minimum(minimum(svdvals(A - R * cis(2π * t / 64) * I)) for t in 0:63)
            end
            Any[name, n, method, N, R, ks0, r0.e.reason, b.ks, b.d, b.gbar, b.γ1, b.γ2, b.ok,
                b.e.reason, b.e.floor, b.e.minσ11, b.e.minσ22, b.e.nevals, b.cnt, b.cnt == N,
                b.cok, dmin, length(cache), round(sum(v.t for v in values(cache)); digits = 2), "", framefile]
        catch err
            Any[name, n, method, N, R, ks0, "", "", "", "", "", "", "", "", "", "", "", "", "", "", "", "",
                "", "", replace(first(sprint(showerror, err), 200), "\t" => " ", "\n" => " "), ""]
        end
        append_row(rec, row)
    end
    @printf("%s (%s): %d radii, record %s\n", name, method, length(rows), rec.file)
end
