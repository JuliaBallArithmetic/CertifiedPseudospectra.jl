# The direct dense certification at the radii of Table 4 (tab:cert), beside the certificate.
#
# For every radius of the certify_feasible records of an operator (by default those of the October
# run, KRYLOV=october: the configurations whose name ends in .october, every shard), the two
# statements the certificate makes at R are certified the direct way, on the whole n × n matrix:
#
#   the floor: a lower bound on σ_min(A − zI) over the circle |z| = R, by check_circle_direct, the
#     arc cover of count_exterior (rem:cover: 64 initial arcs, bisected up to maxdepth = 64, every
#     initial sample tested first) with σ_min(A − zI) bounded below at each point by one svdbox of
#     A − zI (dense_sigma_min_lo) in place of the assembly of thm:assembly;
#   the count: the number of eigenvalues of modulus > R, from one verifyeigall of A per operator
#     (eigencount_outside), refused when a disc meets the circle.
#
# The certificate's own numbers are copied beside each row from the record it read: its cover
# outcome, floor, number of points evaluated, count, and `krylov_t`, the seconds of every frame its
# search over ks tried at that radius (`krylov_nframes` of them: frame, certify_split and cover).
# `dense_min_sigma` is that record's floating-point least σ_min(A − zI) over 64 points of the circle.
#
# MODE=timing writes instead one row per operator with the seconds of one dense_sigma_min_lo at
# the first radius and of the verifyeigall, to size the full run. RADII=N1,N2,... keeps only those
# radii.
#
# MAXEVALS=m stops the cover of a radius after m points, written as reason `budget` with
# cover_ok false: a stop of this driver's, not one of the three outcomes of rem:cover, needed
# because where σ_min(A − zI) is positive but small against R the cover bisects for as many points
# as R/σ_min. Unset or 0, there is no budget, as in certify_feasible.
#
# Record (datadir.jl): data/dense_baseline.<op>[.timing].<commit>.<host>.tsv, one row per radius,
# keyed by N; `floor` and `count` certified, every float written in full.
#
#   wrun JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 bench/dense_baseline.jl names
#                                                       (wrun --cmd 'julia +1.12 --project=bench')
using LinearAlgebra, Printf
using BallArithmetic: BallMatrix, verifyeigall, eigencount_outside
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
include(joinpath(@__DIR__, "datadir.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", string(BLAS.get_num_threads()))))

const SCRIPT = splitext(basename(@__FILE__))[1]
names = split(ARGS[1], ",")
MODE = get(ENV, "MODE", "full")
KRYLOV = get(ENV, "KRYLOV", "october")
RADII = haskey(ENV, "RADII") ? Set(parse.(Int, split(ENV["RADII"], ","))) : nothing
const NTHETA = 64
const MAXDEPTH = 64
const MAXEVALS = parse(Int, get(ENV, "MAXEVALS", "0"))

struct BudgetSpent <: Exception end
# a BudgetSpent thrown inside the threads of the cover reaches here wrapped in a TaskFailedException
isbudget(err) = occursin("BudgetSpent", sprint(showerror, err))

errstring(err) = replace(first(sprint(showerror, err), 200), "\t" => " ", "\n" => " ")

# the verifyeigall of A, on the complex ball matrix (a real matrix has complex eigenvectors), timed
function eigen_inclusions(A)
    t = @elapsed (ve = verifyeigall(BallMatrix(ComplexF64.(A))))
    return ve, t
end

for nm in names
    name = String(nm)
    inputs = [f for f in input_records("certify_feasible", "$(name).qr")
              if occursin(".$(KRYLOV).", basename(f.file))]
    isempty(inputs) && error("no certify_feasible record of $name tagged $KRYLOV on $HOST")
    rows = [r for f in inputs for r in f.rows]
    sort!(unique!(r -> r["N"], rows); by = r -> parse(Int, r["N"]))
    RADII === nothing || filter!(r -> parse(Int, r["N"]) in RADII, rows)
    o = ps_operator(name)
    A = Matrix(o.A)
    n = size(A, 1)
    bA = BallMatrix(A)
    σlo(z) = dense_sigma_min_lo(bA, z)
    inputnames = join(basename.(getfield.(inputs, :file)), ",")

    if MODE == "timing"
        rec = start_record(SCRIPT, "$(name).timing",
            ["operator", "n", "N", "R", "t_svd", "sigma_lo", "t_eig", "spectrum_covered", "error"];
            operator = name, MODE, KRYLOV, inputs = inputnames)
        isempty(recorded_keys(rec.file, "operator")) || continue
        r = first(rows)
        R = parse(Float64, r["R"])
        row = try
            σlo(R)                                   # compilation
            ts = @elapsed (s = σlo(R * cis(0.1)))
            ve, te = eigen_inclusions(A)
            Any[name, n, r["N"], R, ts, s, te, ve.spectrum_covered, ""]
        catch err
            Any[name, n, r["N"], R, "", "", "", "", errstring(err)]
        end
        append_row(rec, row)
        @printf("%s: timing, record %s\n", name, rec.file)
        continue
    end

    rec = start_record(SCRIPT, name,
        ["operator", "n", "N", "R", "cover_ok", "reason", "floor", "nevals", "t_cover", "count",
         "count_ok", "count_eq_N", "t_eig", "spectrum_covered", "krylov_cover_ok", "krylov_reason",
         "krylov_floor", "krylov_nevals", "krylov_count", "krylov_count_ok", "krylov_t",
         "krylov_nframes", "dense_min_sigma", "error"];
        operator = name, MODE, KRYLOV, RADII = RADII === nothing ? "" : join(sort!(collect(RADII)), ","),
        ntheta = NTHETA, maxdepth = MAXDEPTH, MAXEVALS, inputs = inputnames)
    done = Set(first.(recorded_keys(rec.file, "N")))
    all(r -> r["N"] in done, rows) && (@printf("%s: every radius on record\n", name); continue)
    ve, teig = try
        eigen_inclusions(A)
    catch err
        @printf("%s: verifyeigall failed: %s\n", name, errstring(err))
        nothing, NaN
    end
    for r in rows
        N = parse(Int, r["N"])
        string(N) in done && continue
        R = parse(Float64, r["R"])
        kr = Any[r["cover_ok"], r["reason"], r["floor"], r["nevals"], r["count"], r["count_ok"],
                 r["t"], r["nframes"], r["dense_min_sigma"]]
        spent = Threads.Atomic{Int}(0)
        σb(z) = (MAXEVALS > 0 && Threads.atomic_add!(spent, 1) >= MAXEVALS && throw(BudgetSpent());
                 σlo(z))
        cnt, cok = ve === nothing ? (0, false) : eigencount_outside(ve, R)
        cov = ve === nothing ? "" : ve.spectrum_covered
        t0 = time()
        row = try
            chk = check_circle_direct(σb, 0.0, R; nθ = NTHETA, maxdepth = MAXDEPTH)
            Any[name, n, N, R, chk.ok, chk.reason, chk.floor, chk.nevals, time() - t0, cnt, cok,
                cok && cnt == N, teig, cov, kr..., ""]
        catch err
            isbudget(err) ? Any[name, n, N, R, false, "budget", 0.0, MAXEVALS, time() - t0, cnt,
                                cok, cok && cnt == N, teig, cov, kr..., ""] :
                            Any[name, n, N, R, "", "", "", "", time() - t0, cnt, cok,
                                cok && cnt == N, teig, cov, kr..., errstring(err)]
        end
        append_row(rec, row)
    end
    @printf("%s: %d radii, record %s\n", name, length(rows), rec.file)
end
