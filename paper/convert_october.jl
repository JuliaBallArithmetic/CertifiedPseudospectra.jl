# The October 2026 run of the numerics (the CSV files deposited in the Dataverse, doi
# 10.7910/DVN/HOZFS8) written again as CertifiedRecords records, without running anything.
#
# Where the certified numbers come from. The drivers of October wrote R and ḡ at %.17g, which
# gives the double back, but γ1, γ2, the floor of the cover, min σ11, min σ22 and the disc radii
# at %.6g, rounded to nearest, so that the decimal in the CSV need not be a bound. The same
# drivers saved, at every radius, the certificate in a JLD2 file (bench/save_certificate.jl at the
# tag reverse-ritz-reproduce) with those numbers as the doubles that were computed. This script
# takes every certified number from the JLD2 file and checks it against the CSV: the double must
# print as the CSV prints it (%.17g or %.6g, whichever the October driver used), the radius R of
# the file must be the R of the row, the commits in the file must be those of the run, and its
# date must lie inside the run. Any failed check stops the script, and nothing is written for
# that CSV file.
#
#   certify_feasible   gbar, gamma1, gamma2 (far/*), floor, min_sigma11, min_sigma22 (cover/*),
#                      nevals checked, from reach/frames/certify_feasible.<op>.<m>.N<N>.nighthawk.jld2
#   effective_frame    gbar, gamma1, gamma2 (far/*), from reach/frames/effective_frame.<op>.<m>.N<N>...;
#                      gbar1, floor, gbar0 were written at %.17g and are carried from the CSV
#   exp5_bz            gbar, gamma1, gamma2; max_disc_radius as the largest of discs/radii; the
#                      floor of the CSV is that of the cover of the circle, while the file holds the
#                      cover of the exterior (cover/*), so the floor is carried from the CSV at six
#                      digits, marked in the header
#   exp5_bz .discs     radius from discs/radii, matched to the row by centre
#
# reach_diagnostic, ideal_sides and frame_exact_sv measure in floating point and certify nothing;
# their rows are carried from the CSV as they stand, and the header says which columns have six
# digits. Rows the October drivers wrote with no certificate (status error, or no frame) are
# carried with their certified columns empty.
#
# Written: data/<driver>.<configuration>.october.<commit>.<host>.tsv in the dataset directory of
# bench/datadir.jl, one per October CSV, named after the October driver so that paper/tables.jl
# reads it with SOURCE=converted; the header's first line names this script, its parameters name
# the CSV and its SHA-256, the October commits, host, run window and thread settings (as
# rebuild.sh and bzfix.sh set them, not as measured), and the tag. Every row ends with the JLD2
# file and its date. What this cannot recover: the Julia environment of October (its Manifest is
# not kept; the tag rebuilds it from the commits), the threads as measured, the time per radius
# beyond the 0.01 s of the CSV, the dense σmin beyond six digits (it is in no JLD2 file and is a
# floating-point comparison value), and the radii of the five qh1484 shards stopped at 92 hours.
#
#   wrun --cmd 'julia +1.12 --project=paper' paper/convert_october.jl
using CertifiedPseudospectra, CertifiedRecords, JLD2, Printf
include(joinpath(@__DIR__, "..", "bench", "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const OCTOBER = get(ENV, "OCTOBER", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra"))
const TAG = "reverse-ritz-reproduce"
const CONV = package_commit()

# the two runs: rebuild.sh (reach/) and bzfix.sh (bz_exp5/), from their logs in the deposit
const REACH = (; commit = "d9cd05c", ba = "386fdbf", rim = "",
    from = "2026-10-16T10:36:35", to = "2026-10-20T08:19:32",
    log = "rebuild.run.nighthawk.log, logs/rebuild.commits.nighthawk.txt")
const BZ = (; commit = "c1c6580", ba = "386fdbf", rim = "ff173e7",
    from = "2026-10-20T23:09:04", to = "2026-10-21T08:57:56",
    log = "bzfix.run.nighthawk.log, logs/bzfix.commits.nighthawk.txt")
const THREADS = Dict(
    "reach_diagnostic" => "OPENBLAS_NUM_THREADS=8 (rebuild.sh)",
    "frame_exact_sv" => "not set (rebuild.sh)",
    "ideal_sides" => "JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=4 (rebuild.sh)",
    "effective_frame" => "JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 (rebuild.sh)",
    "certify_feasible" => "JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 (rebuild.sh)",
    "exp5_bz" => "JULIA_NUM_THREADS=8 OPENBLAS_NUM_THREADS=2 (bzfix.sh)")
const SIXDIGITS = Dict(
    "reach_diagnostic" => "",
    "frame_exact_sv" => "normG22 floor sigma_ks1",
    "ideal_sides" => "normG22 g12 g21 min_sigma11 s1_sk1 sk1_sq",
    "effective_frame" => "",
    "certify_feasible" => "dense_min_sigma",
    "exp5_bz" => "floor")

# ------------------------------------------------------------------------------------------------

function read_csv(path)
    ls = filter(!isempty, readlines(path))
    h = String.(split(ls[1], ','))
    rows = [String.(split(l, ',')) for l in ls[2:end]]
    all(r -> length(r) == length(h), rows) || error("$path: a row has not $(length(h)) fields")
    return h, rows
end

# the double `v` printed as the October driver printed it is the decimal `s` of the CSV
same(s, v::Real, fmt) = parse(Float64, s) == parse(Float64, fmt == 17 ? @sprintf("%.17g", v) : @sprintf("%.6g", v))
function check(s, v, fmt, what)
    same(s, v, fmt) || error("$what: the JLD2 value $(repr(v)) does not print as the CSV's $s")
    return v
end

function jld(path, run)
    isfile(path) || return nothing
    d = jldopen(path, "r") do f
        Dict(k => f[k] for k in ("meta/R", "meta/commit", "meta/ballarithmetic_commit", "meta/date",
            "meta/host", "far/gbar", "far/gamma1", "far/gamma2", "cover/floor", "cover/nevals",
            "cover/min_sigma11", "cover/min_sigma22", "discs/centres", "discs/radii") if haskey(f, k))
    end
    d["meta/commit"] == run.commit || error("$path: commit $(d["meta/commit"]), the run is $(run.commit)")
    d["meta/ballarithmetic_commit"] == run.ba || error("$path: BallArithmetic $(d["meta/ballarithmetic_commit"])")
    d["meta/host"] == "nighthawk" || error("$path: host $(d["meta/host"])")
    run.from <= d["meta/date"] <= run.to || error("$path: date $(d["meta/date"]) outside the run")
    return d
end

function header(driver, csv, run; extra...)
    run_header(CertifiedPseudospectra, "paper/$SCRIPT.jl"; converted = true,
        source = relpath(csv, OCTOBER), source_sha256 = file_sha256(csv), source_deposit = "doi:10.7910/DVN/HOZFS8",
        october_driver = "bench/$driver.jl", october_host = "nighthawk",
        october_commits = "CertifiedPseudospectra $(run.commit); BallArithmetic $(run.ba)" *
                          (isempty(run.rim) ? "" : "; RigorousInvariantMeasures $(run.rim)"),
        october_run = "$(run.from) to $(run.to) ($(run.log))",
        october_threads = THREADS[driver], tag = TAG,
        certified_from = driver in ("certify_feasible", "effective_frame", "exp5_bz") ? "JLD2 certificates" : "nothing certified",
        six_digit_columns = SIXDIGITS[driver], extra...)
end

function write_converted(driver, config, csv, run, h, rows; extra...)
    file = joinpath(DATA, "$driver.$config.october.$CONV.$HOST.tsv")
    open_record(file, header(driver, csv, run; extra...), h) ||
        error("$file exists: this conversion is already on record")
    append_rows(file, rows)
    println(rpad(basename(file), 72), length(rows), " rows")
    return file
end

col(h, c) = something(findfirst(==(c), h), 0) |> i -> i == 0 ? error("no column $c") : i

# ------------------------------------------------------------------------------------------------
# the certified drivers of rebuild.sh

function convert_reach(driver, file)
    csv = joinpath(OCTOBER, "reach", file)
    config = replace(file, Regex("^$driver\\.") => "", ".nighthawk.csv" => "")
    h, rows = read_csv(csv)
    H = vcat(h, ["jld2", "jld2_date"])
    out = Vector{Vector{Any}}()
    for r in rows
        g(c) = r[col(h, c)]
        set!(c, v) = (r[col(h, c)] = string(v))
        op, m, N = g("operator"), g("method"), g("N")
        frame = joinpath(OCTOBER, "reach", "frames", "$driver.$op.$m.N$N.nighthawk.jld2")
        has = driver == "certify_feasible" ? !isempty(g("ks")) : g("status") != "error"
        d = has ? jld(frame, REACH) : nothing
        if has && d === nothing
            driver == "effective_frame" && g("status") != "found" || error("$frame: missing")
        end
        if d === nothing
            for c in ("gamma1", "gamma2", (driver == "certify_feasible" ? ("floor", "min_sigma11", "min_sigma22") : ())...)
                set!(c, "")
            end
            push!(out, vcat(r, ["", ""]))
            continue
        end
        what = "$file N=$N"
        d["meta/R"] == parse(Float64, g("R")) || error("$what: R of the JLD2 $(d["meta/R"])")
        set!("gbar", check(g("gbar"), d["far/gbar"], 17, "$what gbar"))
        set!("gamma1", check(g("gamma1"), d["far/gamma1"], 6, "$what gamma1"))
        set!("gamma2", check(g("gamma2"), d["far/gamma2"], 6, "$what gamma2"))
        if driver == "certify_feasible"
            set!("floor", check(g("floor"), d["cover/floor"], 6, "$what floor"))
            set!("min_sigma11", check(g("min_sigma11"), d["cover/min_sigma11"], 6, "$what min_sigma11"))
            set!("min_sigma22", check(g("min_sigma22"), d["cover/min_sigma22"], 6, "$what min_sigma22"))
            d["cover/nevals"] == parse(Int, g("nevals")) || error("$what: nevals $(d["cover/nevals"])")
        end
        push!(out, vcat(r, [relpath(frame, OCTOBER), d["meta/date"]]))
    end
    write_converted(driver, config, csv, REACH, H, out)
end

# ------------------------------------------------------------------------------------------------
# exp5_bz of bzfix.sh, with its discs

function convert_bz(KE)
    base = "exp5_bz.k$KE.xi0.1"
    csv = joinpath(OCTOBER, "bz_exp5", "$base.nighthawk.csv")
    dcsv = joinpath(OCTOBER, "bz_exp5", "$base.nighthawk.discs.csv")
    h, rows = read_csv(csv)
    dh, drows = read_csv(dcsv)
    out, dout = Vector{Vector{Any}}(), Vector{Vector{Any}}()
    for r in rows
        g(c) = r[col(h, c)]
        set!(c, v) = (r[col(h, c)] = string(v))
        N = g("N")
        frame = joinpath(OCTOBER, "bz_exp5", "frames", "$base.N$N.nighthawk.jld2")
        d = jld(frame, BZ)
        d === nothing && error("$frame: missing")
        what = "$base N=$N"
        d["meta/R"] == parse(Float64, g("R")) || error("$what: R of the JLD2")
        set!("gbar", check(g("gbar"), d["far/gbar"], 17, "$what gbar"))
        set!("gamma1", check(g("gamma1"), d["far/gamma1"], 6, "$what gamma1"))
        set!("gamma2", check(g("gamma2"), d["far/gamma2"], 6, "$what gamma2"))
        if g("cover_ok") == "true"
            rad = d["discs/radii"]
            set!("max_disc_radius", check(g("max_disc_radius"), maximum(rad; init = 0.0), 6, "$what max_disc_radius"))
            for x in drows
                x[col(dh, "N")] == N || continue
                c = complex(parse(Float64, x[col(dh, "re_center")]), parse(Float64, x[col(dh, "im_center")]))
                i = findall(==(c), d["discs/centres"])
                if length(i) == 1
                    x[col(dh, "radius")] = string(check(x[col(dh, "radius")], rad[i[1]], 6, "$what disc $c"))
                    push!(dout, vcat(x, [relpath(frame, OCTOBER), d["meta/date"]]))
                elseif isempty(i) && x[col(dh, "radius")] == "NaN"
                    push!(dout, vcat(x, [relpath(frame, OCTOBER), d["meta/date"]]))   # a disc not closed
                else
                    error("$what: disc $c matches $(length(i)) discs of the JLD2")
                end
            end
        end
        push!(out, vcat(r, [relpath(frame, OCTOBER), d["meta/date"]]))
    end
    write_converted("exp5_bz", "k$KE.xi0.1", csv, BZ, vcat(h, ["jld2", "jld2_date"]), out)
    write_converted("exp5_bz", "k$KE.xi0.1.discs", dcsv, BZ, vcat(dh, ["jld2", "jld2_date"]), dout)
end

# ------------------------------------------------------------------------------------------------
# the floating-point drivers, carried as they stand

function carry(driver, file, config; split_by = nothing)
    csv = joinpath(OCTOBER, "reach", file)
    h, rows = read_csv(csv)
    if split_by === nothing
        write_converted(driver, config, csv, REACH, h, rows)
    else
        k = col(h, split_by)
        for v in unique(r[k] for r in rows)
            write_converted(driver, v, csv, REACH, h, [r for r in rows if r[k] == v])
        end
    end
end

println("# paper/$SCRIPT.jl on $HOST, commit $CONV; October data from $OCTOBER")
carry("reach_diagnostic", "reach_diagnostic.nighthawk.csv", "all")
carry("frame_exact_sv", "frame_exact_sv.nighthawk.csv", ""; split_by = "operator")
for f in sort(readdir(joinpath(OCTOBER, "reach")))
    m = match(r"^ideal_sides\.(.+)\.nighthawk\.csv$", f)
    m === nothing || carry("ideal_sides", f, m[1])
end
for driver in ("effective_frame", "certify_feasible"), f in sort(readdir(joinpath(OCTOBER, "reach")))
    startswith(f, "$driver.") && endswith(f, ".nighthawk.csv") && convert_reach(driver, f)
end
convert_bz(12)
convert_bz(16)
