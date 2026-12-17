# Whether the gap radii R = sqrt(|λ_N||λ_{N+1}|) of the drivers are the same from one run to the
# next. Nothing here is certified. Every driver of the numerics takes its radii from the dense
# eigenvalues of A: reach_diagnostic, ideal_sides and effective_frame from `eigvals(A)`,
# frame_exact_sv from `eigen(A)`, certify_feasible from the record of effective_frame. For each
# operator, each number of BLAS threads in BLASLIST and each of the two routes, each as it is and
# through one_blas_thread of datadir.jl (the drivers since that change), this computes the
# moduli λ sorted decreasingly, the gaps N (λ_N > λ_{N+1}(1 + 1e-9), as the drivers test them) and
# R at every gap, and writes them in full.
#
# Record (datadir.jl): data/radii_determinism.<TAG>.<commit>.<host>.tsv, one row per (operator,
# blas, route, N). Two runs with different TAG are compared row by row; `ngaps` and `sha` (Base.hash
# of λ, comparable between runs of one Julia version) say at a glance whether the whole spectrum came out the same.
#
#   wrun --cmd 'julia +1.12 --project=bench' TAG=a BLASLIST=1,2,64 bench/radii_determinism.jl [ops]
using LinearAlgebra
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
include(joinpath(@__DIR__, "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const OPS = ["nos3", "davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb200", "rdb800l",
    "landau400", "kahan500", "grcar500", "olm1000", "rdb2048", "qh1484", "hatano2000"]
names = isempty(ARGS) ? OPS : String.(split(ARGS[1], ","))
blaslist = parse.(Int, split(get(ENV, "BLASLIST", "1,2,64"), ","))
TAG = get(ENV, "TAG", "a")

rec = start_record(SCRIPT, TAG, ["operator", "n", "blas", "route", "ngaps", "sha", "N", "R",
    "lamN", "lamN1"]; operators = join(names, ","), blaslist = join(blaslist, ","))
for name in names
    A = Matrix(ps_operator(name).A)
    n = size(A, 1)
    for b in blaslist, route in ("eigvals", "eigen", "eigvals_one_blas_thread", "eigen_one_blas_thread")
        BLAS.set_num_threads(b)
        ev() = startswith(route, "eigvals") ? sort(abs.(eigvals(A)); rev = true) :
               (E = eigen(A); abs.(E.values[sortperm(abs.(E.values); rev = true)]))
        lam = endswith(route, "one_blas_thread") ? one_blas_thread(ev) : ev()
        gaps = [N for N in 1:(n - 1) if lam[N] > lam[N + 1] * (1 + 1e-9)]
        h = string(hash(lam); base = 16)   # equal arrays of doubles hash equally in one Julia version
        for N in gaps
            append_row(rec, Any[name, n, b, route, length(gaps), h, N, sqrt(lam[N] * lam[N + 1]),
                lam[N], lam[N + 1]])
        end
        println(name, " blas ", b, " ", route, ": ", length(gaps), " gaps, sha ", h)
    end
end
