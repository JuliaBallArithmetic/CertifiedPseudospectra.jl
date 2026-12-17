# Dense diagnostic of what the frame of def:Q can reach, for every operator of pseudospectra_ops.jl
# (Section sec:numnecessary, Figure fig:necessary, Table tab:necessary). Nothing here is
# certified. For each gap radius R = sqrt(|λ_N||λ_{N+1}|) between distinct eigenvalue moduli, N
# eigenvalues lie outside R; prop:frame gives ḡ ≥ ‖G22‖ ≥ σ_{2d+1}(A) for any frame of dimension
# d, so d_min(R) = min{d : σ_{2d+1}(A) < R} is the least frame dimension at which ḡ < R is
# possible at all. `sep_ok` records σ_{2N+1}(A) < R: whether a frame carrying only those N
# eigenvalues could have ‖G22‖ < R.
#
# Record (datadir.jl): data/reach_diagnostic.all.<commit>.<host>.tsv, one row per (operator, N),
# every float written in full; an operator already on record at this commit is not computed again.
# `seconds_dense` is the time of the dense eigenvalues and singular values of that operator, the
# number the paper quotes summed over the operators. The operators are those of the paper unless
# ARGS[1] lists others, comma-separated.
#
#   wrun OPENBLAS_NUM_THREADS=16 bench/reach_diagnostic.jl     (wrun --cmd 'julia +1.12 --project=bench')
using LinearAlgebra
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
include(joinpath(@__DIR__, "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const PAPER_OPERATORS = ["rdb200", "rdb800l", "rdb2048", "rdb5000", "nos3", "olm1000", "qh1484",
    "grcar500", "kahan500", "davies200", "airy200", "orrsom200", "landau400", "hatano2000",
    "convdiff_cheb200"]

names = isempty(ARGS) ? PAPER_OPERATORS : String.(split(ARGS[1], ","))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", string(BLAS.get_num_threads()))))

rec = start_record(SCRIPT, "all",
    ["operator", "n", "N", "R", "lamN", "lamN1", "sigma_2N1", "dmin", "sep_ok", "seconds_dense"];
    operators = join(names, ","))
done = Set(first.(recorded_keys(rec.file, "operator")))

for name in names
    name in done && (println("$name: on record"); continue)
    t = @elapsed begin
        A = Matrix(ps_operator(name).A)
        n = size(A, 1)
        lam, s = one_blas_thread(() -> (sort(abs.(eigvals(A)); rev = true), svdvals(A)))
    end
    rows = Vector{Any}[]
    for N in 1:(n - 1)
        lam[N] > lam[N + 1] * (1 + 1e-9) || continue
        R = sqrt(lam[N] * lam[N + 1])
        j = findfirst(<(R), s)
        dmin = j === nothing ? -1 : max(cld(j - 1, 2), 0)
        sep_ok = 2N + 1 <= n && s[2N + 1] < R
        push!(rows, Any[name, n, N, R, lam[N], lam[N + 1], 2N + 1 <= n ? s[2N + 1] : NaN, dmin, sep_ok,
                        round(t; digits = 2)])
    end
    foreach(r -> append_row(rec, r), rows)
    println("$name n=$n done in $(round(t; digits = 1)) s, $(length(rows)) gaps")
end
println("record ", rec.file)
