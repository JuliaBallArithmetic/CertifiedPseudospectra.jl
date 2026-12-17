# The tables of the numerics section of the paper (tab:necessary, tab:sides, tab:gbar, tab:framesv,
# tab:cert, tab:bz), computed from the records of the experiments by the definitions in the tables'
# captions. Nothing is certified here: the script counts, takes medians and ratios of the numbers on
# record, and formats them.
#
# Three sources (SOURCE in the environment):
#
#   records   (default) the latest record of each driver for this host in the dataset directory
#             of bench/datadir.jl; records tagged .replay or .rerun, and the converted ones, are
#             not read
#   converted the records paper/convert_october.jl wrote from the October CSV files and the
#             certificates saved with them (configurations ending in .october)
#   october   the CSV files of the run of October 2026 deposited in the Dataverse (doi
#             10.7910/DVN/HOZFS8), in ~/ResearchData/KrylovPseudospectra_Data/pseudospectra (or
#             OCTOBER): reach/*.nighthawk.csv and bz_exp5/exp5_bz.k<KE>.xi0.1.nighthawk.csv
#
# Written (datadir.jl):
#
#   standard output                                    the summary in the form of the one-off
#                                                      rebuild_tables.jl of 2026-10-20, whose
#                                                      output rebuild_tables.nighthawk.txt is in
#                                                      the October deposit
#   data/tables.<source>.<commit>.<host>.tsv           a record: one row per table, row and column,
#                                                      every number in full
#   data/tables.<source>.<commit>.<host>.tex           the body of each tabular, between \midrule
#                                                      and \bottomrule, in the paper's row order
#
# With CHECK=<path to main.tex> the rows of the .tex are compared with those of the same tables in
# the paper, after removing white space, and every row that differs is printed with both versions;
# the exit status is the number of rows that differ.
#
#   wrun SOURCE=october CHECK=$HOME/Write/KrylovPseudospectra/main.tex paper/tables.jl
#                                                    (wrun --cmd 'julia +1.12 --project=paper')
#
# checked: gkl -- here only the label of a frame in the column `frame` of frame_exact_sv's record;
# two_sided_frame and choose_frame build frames, and nothing in this file does.
using DelimitedFiles, Statistics, Printf
include(joinpath(@__DIR__, "..", "bench", "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const SOURCE = get(ENV, "SOURCE", "records")
SOURCE in ("records", "converted", "october") || error("SOURCE must be records, converted or october")
const OCTOBER = get(ENV, "OCTOBER", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra"))

# ------------------------------------------------------------------------------------------------
# reading: rows as Dict{String,String}, whichever the source

function read_csv(p)
    data, hdr = readdlm(p, ',', String; header = true)
    h = vec(String.(hdr))
    return [Dict(h[j] => data[i, j] for j in eachindex(h)) for i in 1:size(data, 1)]
end

const READ = String[]          # the files read, for the header of the record

"""
    rows(script, prefix) -> Vector{Dict{String,String}}

The rows of `script` for the configurations `prefix` and `prefix.*`, never the .discs ones: from
the latest records (input_records, without .replay and .rerun; SOURCE=converted reads only the
configurations ending in .october, SOURCE=records only the others), or from the October CSV files named
`script.prefix.nighthawk.csv` or `script.prefix.*.nighthawk.csv` (not the .discs ones).
"""
function rows(script, prefix)
    if SOURCE != "october"
        keep(f) = !occursin(r"\.(replay|rerun|discs)\.", f) && occursin(".october.", f) == (SOURCE == "converted")
        recs = filter(r -> keep(basename(r.file)), input_records(script, prefix))
        append!(READ, basename.(getfield.(recs, :file)))
        return reduce(vcat, [r.rows for r in recs]; init = Dict{String,String}[])
    end
    dir = joinpath(OCTOBER, script == "exp5_bz" ? "bz_exp5" : "reach")
    isdir(dir) || return Dict{String,String}[]
    fs = sort(filter(f -> (f == "$script.$prefix.nighthawk.csv" ||
                           startswith(f, "$script.$prefix.") && endswith(f, ".nighthawk.csv")) &&
                          !endswith(f, ".discs.nighthawk.csv"), readdir(dir)))
    append!(READ, fs)
    return reduce(vcat, [read_csv(joinpath(dir, f)) for f in fs]; init = Dict{String,String}[])
end

"""
    rows_one(script, configs) -> Vector{Dict{String,String}}

For a driver that wrote one CSV for every operator in October (`script.nighthawk.csv`) and now
writes one record per configuration: the rows of all `configs`.
"""
function rows_one(script, configs)
    SOURCE != "october" && return reduce(vcat, [rows(script, c) for c in configs])
    f = joinpath(OCTOBER, "reach", "$script.nighthawk.csv")
    isfile(f) || return Dict{String,String}[]      # a partial directory (OCTOBER of a test run)
    push!(READ, "$script.nighthawk.csv")
    return read_csv(f)
end

num(x) = x == "" ? NaN : parse(Float64, x)
med(v) = isempty(v) ? NaN : median(v)

# ------------------------------------------------------------------------------------------------
# formatting the LaTeX cells

"""
    sig(x, s; strip = false, sci = false)

`x` rounded to `s` significant digits, trailing zeros kept unless `strip`; written m·10^e when
`sci` or when the rounded value lies outside [1e-3, 1e4). `---` for NaN.
"""
function sig(x::Real, s::Int; strip::Bool = false, sci::Bool = false)
    isnan(x) && return "---"
    x == 0 && return "0"
    v = round(x; sigdigits = s)
    e = floor(Int, log10(abs(v)))
    plain = !sci && 1e-3 <= abs(v) < 1e4
    str = plain ? @sprintf("%.*f", max(s - 1 - e, 0), v) : @sprintf("%.*f", s - 1, v / 10.0^e)
    strip && occursin('.', str) && (str = rstrip(rstrip(str, '0'), '.'))
    return plain ? str : "$(str)\\cdot10^{$(e)}"
end
math(s) = s == "---" ? "---" : "\$$s\$"
tt(op) = "\\texttt{$(replace(op, "_" => "\\_"))}"
latexrow(cells) = join(cells, " & ") * "\\\\"

# ------------------------------------------------------------------------------------------------

const OPS = ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb2048", "rdb5000",
       "rdb200", "rdb800l", "kahan500", "hatano2000", "qh1484", "landau400", "grcar500", "olm1000"]

const SUMMARY = Vector{Any}[]                 # table, row, column, value
note!(table, row, pairs) = foreach(((c, v),) -> push!(SUMMARY, Any[table, row, c, v]), pairs)
const TEX = Dict{String, Vector{String}}()

println("# paper/", SCRIPT, ".jl on ", HOST, ", commit ", package_commit(), ", source ", SOURCE)

# tab:necessary
println("\n## tab:necessary (reach_diagnostic, N <= n/4)")
TEX["tab:necessary"] = String[]
let R = SOURCE != "october" ? rows("reach_diagnostic", "all") : rows_one("reach_diagnostic", ())
    for op in OPS
        r = filter(x -> x["operator"] == op && num(x["N"]) <= num(x["n"]) / 4, R)
        isempty(r) && (println(op, ": no rows"); continue)
        n = Int(num(r[1]["n"]))
        N = num.(getindex.(r, "N")); d = num.(getindex.(r, "dmin"))
        ok = d .<= N
        firstN = any(ok) ? Int(minimum(N[ok])) : -1
        m = med(d ./ N); ex = Int(maximum(max.(0, d .- N)))
        @printf("%-17s n %5d gaps %4d dmin<=N %4d firstN %s median %.2f maxexcess %d\n", op, n,
            length(r), count(ok), firstN < 0 ? "---" : string(firstN), m, ex)
        note!("tab:necessary", op, ["n" => n, "gaps" => length(r), "dmin_le_N" => count(ok),
            "first_N" => firstN, "median_dmin_over_N" => m, "max_excess" => ex])
        push!(TEX["tab:necessary"], latexrow([tt(op), math(string(n)), math(string(length(r))),
            math(string(count(ok))), firstN < 0 ? "---" : math(string(firstN)), math(@sprintf("%.2f", m)),
            math(string(ex))]))
    end
end

# tab:sides
println("\n## tab:sides (ideal_sides)")
const SIDES_ORDER = ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb200",
    "rdb800l", "landau400", "kahan500", "grcar500", "olm1000", "rdb2048", "qh1484", "hatano2000"]
let tex = Dict{String,String}()
    for op in vcat(OPS[1:6], OPS[8:end])
        r = filter(x -> x["operator"] == op, rows("ideal_sides", op))
        isempty(r) && (println(op, ": no file"); continue)
        radii = length(unique(num.(getindex.(r, "N"))))
        st = unique(string.(getindex.(r, "status")))
        print(@sprintf("%-17s radii %4d", op, radii))
        note!("tab:sides", op, ["radii" => radii])
        cells = [tt(op), math(string(radii))]
        for side in ("right", "left", "both")
            f = filter(x -> x["side"] == side && x["status"] == "found", r)
            q = num.(getindex.(f, "dimQ")) ./ num.(getindex.(f, "N"))
            print(@sprintf("  %s met %4d dimQ/N %s", side, length(f), isempty(q) ? "---" : @sprintf("%.2f", med(q))))
            note!("tab:sides", op, ["$(side)_met" => length(f), "$(side)_median_dimQ_over_N" => med(q)])
            push!(cells, math(string(length(f))), math(sig(med(q), 3)))
        end
        println("  statuses ", join(st, ","))
        tex[op] = latexrow(cells)
    end
    TEX["tab:sides"] = [tex[op] for op in SIDES_ORDER if haskey(tex, op)]
end

# tab:gbar, its rows in the order of the median ratio
println("\n## tab:gbar (effective_frame, qr)")
let tex = Tuple{Float64,String}[]
    for op in OPS
        r = filter(x -> x["operator"] == op, rows("effective_frame", "$op.qr"))
        isempty(r) && (println(op, ": no file"); continue)
        n = num(r[1]["n"])
        st = unique(string.(getindex.(r, "status")))
        found = filter(x -> x["status"] == "found" && num(x["gbar"]) < num(x["R"]) && num(x["dimQ"]) <= n / 2, r)
        g = filter(x -> !isnan(num(x["normG22"])) && num(x["normG22"]) > 0, r)
        ratio = num.(getindex.(g, "gbar")) ./ num.(getindex.(g, "normG22"))
        ratio1 = num.(getindex.(g, "gbar1")) ./ num.(getindex.(g, "normG22"))
        errs = count(x -> string(x["error"]) != "", r)
        m, m1 = med(ratio), med(ratio1)
        mx, mn = isempty(ratio) ? (NaN, NaN) : (maximum(ratio), minimum(ratio))
        @printf("%-17s radii %4d gbar<R %4d median %.3f largest %.3f min %.3f median1 %.3g  (ratios over %d rows; errors %d; statuses %s)\n",
            op, length(r), length(found), m, mx, mn, m1, length(g), errs, join(st, ","))
        note!("tab:gbar", op, ["radii" => length(r), "gbar_lt_R" => length(found), "median" => m,
            "largest" => mx, "least" => mn, "median_order_one" => m1, "rows_with_normG22" => length(g)])
        push!(tex, (isnan(m) ? Inf : m, latexrow([tt(op), math(string(length(r))), math(string(length(found))),
            isnan(m) ? "---" : math(@sprintf("%.3f", m)), isnan(mx) ? "---" : math(@sprintf("%.3f", mx)),
            math(sig(m1, 3))])))
    end
    TEX["tab:gbar"] = last.(sort(tex; by = first))
end

# tab:framesv
println("\n## tab:framesv (frame_exact_sv)")
# the frames of the table, (operator, N, k_s), as chosen for the paper among those on record; the
# column "bidiag." is the frame `gkl`, "dense SVD" the frame `exactsv`
const FRAMESV = [("davies200", 11, 10), ("davies200", 30, 30), ("olm1000", 1, 197), ("olm1000", 250, 125),
    ("qh1484", 2, 82), ("qh1484", 94, 214), ("landau400", 21, 89), ("landau400", 41, 79), ("landau400", 60, 70)]
let F = rows_one("frame_exact_sv", ["davies200", "landau400", "olm1000", "qh1484"])
    for x in F
        @printf("%-10s N %4d R %.4g K %d ks %d %-8s d %4d normG22 %.3g floor %.3g sigma_ks1 %.3g\n",
            x["operator"], Int(num(x["N"])), num(x["R"]), Int(num(x["K"])), Int(num(x["ks"])),
            x["frame"], Int(num(x["dimQ"])), num(x["normG22"]), num(x["floor"]), num(x["sigma_ks1"]))
    end
    TEX["tab:framesv"] = String[]
    for (op, N, ks) in FRAMESV
        any(x -> x["operator"] == op, F) || (println(op, ": no rows"); continue)
        sel(fr) = only(filter(x -> x["operator"] == op && x["N"] == string(N) && x["ks"] == string(ks) &&
                                   x["frame"] == fr, F))
        g, e = sel("gkl"), sel("exactsv")
        note!("tab:framesv", "$op.N$N.ks$ks", ["R" => num(g["R"]), "d" => num(g["dimQ"]),
            "normG22_bidiag" => num(g["normG22"]), "normG22_dense_svd" => num(e["normG22"]),
            "sigma_2d1" => num(g["floor"]), "sigma_ks1" => num(g["sigma_ks1"])])
        s3(c, x) = math(sig(num(x[c]), 3; strip = true))
        push!(TEX["tab:framesv"], latexrow([tt(op), math(string(N)), math(sig(num(g["R"]), 4; strip = true)),
            math(string(ks)), math(g["dimQ"]), s3("normG22", g), s3("normG22", e), s3("floor", g),
            s3("sigma_ks1", g)]))
    end
end

# tab:cert
println("\n## tab:cert (certify_feasible)")
TEX["tab:cert"] = String[]
for op in ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb200", "rdb800l",
           "kahan500", "rdb2048", "hatano2000", "rdb5000"]   # qh1484 is not in Table 4
    r = filter(x -> x["operator"] == op, rows("certify_feasible", "$op.qr"))
    c = filter(x -> string(x["cover_ok"]) == "true" && string(x["count_ok"]) == "true", r)
    f1 = count(x -> num(x["nframes"]) == 1, c)
    N = num.(getindex.(c, "N"))
    q = num.(getindex.(c, "dimQ")) ./ N
    s = [num(x["floor"]) / num(x["dense_min_sigma"]) for x in c if num(x["dense_min_sigma"]) > 0]
    cnt = count(x -> num(x["count"]) == num(x["N"]), c)
    errs = count(x -> string(x["error"]) != "", r)
    reasons = Dict{String,Int}(); for x in r; k = string(x["reason"]); reasons[k] = get(reasons, k, 0) + 1; end
    mq, ms = med(q), med(s)
    @printf("%-17s radii %4d certified %4d frame1 %4d N %s median dimQ/N %s floor/smin %s count==N %d errors %d reasons %s\n",
        op, length(r), length(c), f1, isempty(N) ? "---" : "$(Int(minimum(N)))-$(Int(maximum(N)))",
        isempty(q) ? "---" : @sprintf("%.3g", mq), isempty(s) ? "---" : @sprintf("%.2g", ms),
        cnt, errs, reasons)
    note!("tab:cert", op, ["radii" => length(r), "certified" => length(c), "at_that_frame" => f1,
        "N_min" => isempty(N) ? NaN : minimum(N), "N_max" => isempty(N) ? NaN : maximum(N),
        "median_dimQ_over_N" => mq, "median_floor_over_dense_min_sigma" => ms, "count_eq_N" => cnt])
    nr = isempty(N) ? "---" : minimum(N) == maximum(N) ? math(string(Int(minimum(N)))) :
         "\$$(Int(minimum(N)))\$--\$$(Int(maximum(N)))\$"
    push!(TEX["tab:cert"], latexrow([tt(op), math(string(length(r))), math(string(length(c))),
        isempty(c) ? "---" : math(string(f1)), nr,
        isempty(q) ? "---" : math(mq < 100 ? @sprintf("%.1f", mq) : @sprintf("%.0f", mq)),
        math(sig(ms, 2; sci = true))]))
end

# tab:bz, the radii with N <= 7
println("\n## tab:bz (exp5_bz)")
TEX["tab:bz"] = String[]
for KE in (12, 16)
    r = rows("exp5_bz", "k$KE.xi0.1")
    cols = ["KE", "xi", "N", "R", "ks", "dimQ", "gbar", "gamma1", "gamma2", "cover_ok", "reason", "floor",
            "count", "ndiscs", "discs_ok", "max_disc_radius", "dense_in_discs", "nframes", "t"]
    println(join(cols, " | "))
    foreach(x -> println(join([x[c] for c in cols], " | ")), r)
    for (i, x) in enumerate(filter(x -> num(x["N"]) <= 7, r))
        ok = x["cover_ok"] == "true"
        note!("tab:bz", "k$KE.N$(x["N"])", vcat([c => num(x[c]) for c in ("R", "dimQ", "gbar", "count",
            "max_disc_radius", "t")], ["cover_ok" => ok]))
        push!(TEX["tab:bz"], latexrow([i == 1 ? "\$2^{$KE}\$" : "", math(x["N"]), math(sig(num(x["R"]), 3)),
            ok ? math(x["dimQ"]) : "---", ok ? math(sig(num(x["gbar"]), 3)) : "---",
            ok ? math(x["count"]) : "---", ok ? math(sig(num(x["max_disc_radius"]), 3)) : "---",
            math(string(round(Int, num(x["t"]), RoundNearestTiesAway)))]))
    end
end

# ------------------------------------------------------------------------------------------------
# the record and the LaTeX

const ORDER = ["tab:necessary", "tab:sides", "tab:gbar", "tab:framesv", "tab:cert", "tab:bz"]
rec = start_record(SCRIPT, SOURCE, ["table", "row", "column", "value"]; path = "paper/$SCRIPT.jl",
    source = SOURCE, october = SOURCE == "october" ? OCTOBER : "", inputs = join(unique(READ), ","))
rec.created || error("$(rec.file) exists: the tables of this commit and source are already on record")
foreach(r -> append_row(rec, r), SUMMARY)
texfile = replace(rec.file, r"\.tsv$" => ".tex")
open(texfile, "w") do io
    println(io, "% paper/$SCRIPT.jl, source $SOURCE, CertifiedPseudospectra $(package_commit()), $HOST")
    for t in ORDER
        println(io, "% ", t)
        foreach(l -> println(io, l), TEX[t])
    end
end
println("\nrecord ", rec.file, "\nLaTeX  ", texfile)

# ------------------------------------------------------------------------------------------------
# CHECK: the rows against those of the paper

"The rows between \\midrule and \\bottomrule of the table labelled `label` in `tex`."
function paper_rows(tex::String, label)
    i = findfirst("\\label{$label}", tex)
    a = findnext("\\midrule", tex, last(i))
    b = findnext("\\bottomrule", tex, last(a))
    return filter(!isempty, strip.(split(tex[(last(a) + 1):(first(b) - 1)], "\n")))
end
squash(s) = replace(s, r"\s+" => "")

if haskey(ENV, "CHECK")
    tex = read(ENV["CHECK"], String)
    bad = 0
    println("\n## check against ", ENV["CHECK"])
    for t in ORDER
        p, m = paper_rows(tex, t), TEX[t]
        n = max(length(p), length(m))
        nb = 0
        for i in 1:n
            a = i <= length(p) ? p[i] : "(no row)"
            b = i <= length(m) ? m[i] : "(no row)"
            squash(a) == squash(b) && continue
            nb += 1
            println("$t row $i\n  paper:    $a\n  computed: $b")
        end
        println("$t: $(n - nb) of $n rows equal")
        global bad += nb
    end
    exit(min(bad, 125))
end
