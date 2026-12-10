# The tables of the numerics section of the paper (tab:necessary, tab:sides, tab:gbar, tab:framesv,
# tab:cert, tab:bz), computed from the CSV files the experiments wrote, by the definitions in the
# tables' captions. Nothing is certified here: the script only counts, takes medians and ratios of
# the numbers on record, and prints them to standard output.
#
#   julia --project=bench bench/paper_tables.jl > paper_tables.<host>.txt
#
# The data directory is that of datadir.jl: ~/ResearchData/KrylovPseudospectra_Data/pseudospectra,
# or PSOUT. DelimitedFiles and Statistics are loaded from the standard library.
#
# This is the one-off rebuild_tables.jl of 2026-10-20 (nighthawk), which read the rebuild in
# ~/scratch/rebuild and was kept beside its output as rebuild_tables.jl.txt; the definitions are
# unchanged, and only the data directory and the header line differ.
using DelimitedFiles, Statistics, Printf

include(joinpath(@__DIR__, "datadir.jl"))

const D = PSOUT
const SCRIPT = splitext(basename(@__FILE__))[1]
const host = readchomp(`hostname -s`)
const commit = try
    readchomp(`git -C $(@__DIR__) rev-parse --short HEAD`)
catch
    "unknown"
end
println("# ", SCRIPT, " on ", host, ", commit ", commit, ", data ", D)

function load(paths)
    rows = Dict{String,Any}[]
    for p in paths
        data, hdr = readdlm(p, ','; header = true)
        h = vec(String.(hdr))
        for i in 1:size(data, 1)
            push!(rows, Dict(h[j] => data[i, j] for j in eachindex(h)))
        end
    end
    rows
end
num(x) = x isa Number ? Float64(x) : (x == "" ? NaN : parse(Float64, string(x)))
med(v) = isempty(v) ? NaN : median(v)
reach(f...) = joinpath(D, "reach", f...)
glob(prefix) = sort(filter(f -> startswith(f, prefix) && endswith(f, ".csv"), readdir(reach())))

ops = ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb2048", "rdb5000",
       "rdb200", "rdb800l", "kahan500", "hatano2000", "qh1484", "landau400", "grcar500", "olm1000"]

println("\n## tab:necessary (reach_diagnostic, N <= n/4)")
R = load([reach("reach_diagnostic.nighthawk.csv")])
for op in ops
    r = filter(x -> x["operator"] == op && num(x["N"]) <= num(x["n"]) / 4, R)
    isempty(r) && (println(op, ": no rows"); continue)
    n = Int(num(r[1]["n"]))
    N = num.(getindex.(r, "N")); d = num.(getindex.(r, "dmin"))
    ok = d .<= N
    @printf("%-17s n %5d gaps %4d dmin<=N %4d firstN %s median %.2f maxexcess %d\n", op, n,
        length(r), count(ok), any(ok) ? string(Int(minimum(N[ok]))) : "---",
        med(d ./ N), Int(maximum(max.(0, d .- N))))
end

println("\n## tab:sides (ideal_sides)")
for op in vcat(ops[1:6], ops[8:end])
    fs = glob("ideal_sides.$op.")
    isempty(fs) && (println(op, ": no file"); continue)
    r = load(reach.(fs))
    r = filter(x -> x["operator"] == op, r)
    radii = length(unique(num.(getindex.(r, "N"))))
    st = unique(string.(getindex.(r, "status")))
    print(@sprintf("%-17s radii %4d", op, radii))
    for side in ("right", "left", "both")
        s = filter(x -> x["side"] == side, r)
        f = filter(x -> x["status"] == "found", s)
        q = num.(getindex.(f, "dimQ")) ./ num.(getindex.(f, "N"))
        print(@sprintf("  %s met %4d dimQ/N %s", side, length(f), isempty(q) ? "---" : @sprintf("%.2f", med(q))))
    end
    println("  statuses ", join(st, ","))
end

println("\n## tab:gbar (effective_frame, qr)")
for op in ops
    fs = filter(f -> occursin(".qr.", f), glob("effective_frame.$op."))
    isempty(fs) && (println(op, ": no file"); continue)
    r = filter(x -> x["operator"] == op, load(reach.(fs)))
    n = num(r[1]["n"])
    st = unique(string.(getindex.(r, "status")))
    found = filter(x -> x["status"] == "found" && num(x["gbar"]) < num(x["R"]) && num(x["dimQ"]) <= n / 2, r)
    g = filter(x -> !isnan(num(x["normG22"])) && num(x["normG22"]) > 0, r)
    ratio = num.(getindex.(g, "gbar")) ./ num.(getindex.(g, "normG22"))
    ratio1 = num.(getindex.(g, "gbar1")) ./ num.(getindex.(g, "normG22"))
    errs = count(x -> string(x["error"]) != "", r)
    @printf("%-17s radii %4d gbar<R %4d median %.3f largest %.3f min %.3f median1 %.3g  (ratios over %d rows; errors %d; statuses %s)\n",
        op, length(r), length(found), med(ratio), isempty(ratio) ? NaN : maximum(ratio),
        isempty(ratio) ? NaN : minimum(ratio), med(ratio1), length(g), errs, join(st, ","))
end

println("\n## tab:framesv (frame_exact_sv)")
F = load([reach("frame_exact_sv.nighthawk.csv")])
for x in F
    @printf("%-10s N %4d R %.4g K %d ks %d %-8s d %4d normG22 %.3g floor %.3g sigma_ks1 %.3g\n",
        x["operator"], Int(num(x["N"])), num(x["R"]), Int(num(x["K"])), Int(num(x["ks"])),
        x["frame"], Int(num(x["dimQ"])), num(x["normG22"]), num(x["floor"]), num(x["sigma_ks1"]))
end

println("\n## tab:cert (certify_feasible)")
for op in ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb200", "rdb800l",
           "kahan500", "qh1484", "rdb2048", "hatano2000", "rdb5000"]
    r = filter(x -> x["operator"] == op, load(reach.(glob("certify_feasible.$op."))))
    c = filter(x -> string(x["cover_ok"]) == "true" && string(x["count_ok"]) == "true", r)
    f1 = count(x -> num(x["nframes"]) == 1, c)
    N = num.(getindex.(c, "N"))
    q = num.(getindex.(c, "dimQ")) ./ N
    s = [num(x["floor"]) / num(x["dense_min_sigma"]) for x in c if num(x["dense_min_sigma"]) > 0]
    cnt = count(x -> num(x["count"]) == num(x["N"]), c)
    errs = count(x -> string(x["error"]) != "", r)
    reasons = Dict{String,Int}(); for x in r; k = string(x["reason"]); reasons[k] = get(reasons, k, 0) + 1; end
    @printf("%-17s radii %4d certified %4d frame1 %4d N %s median dimQ/N %s floor/smin %s count==N %d errors %d reasons %s\n",
        op, length(r), length(c), f1, isempty(N) ? "---" : "$(Int(minimum(N)))-$(Int(maximum(N)))",
        isempty(q) ? "---" : @sprintf("%.3g", med(q)), isempty(s) ? "---" : @sprintf("%.2g", med(s)),
        cnt, errs, reasons)
end

println("\n## tab:bz (exp5_bz)")
for KE in (12, 16)
    p = joinpath(D, "bz_exp5", "exp5_bz.k$KE.xi0.1.nighthawk.csv")
    data, hdr = readdlm(p, ','; header = true)
    println(join(vec(hdr), " | "))
    for i in 1:size(data, 1); println(join(data[i, :], " | ")); end
end
