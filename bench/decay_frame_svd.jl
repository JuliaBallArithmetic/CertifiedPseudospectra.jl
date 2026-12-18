# Data for figures/decay_frame.pdf (sec:numdecay): for every ks = 1, 2, ..., 256 (while the frame
# stays below n), the frame of def:Q at R (two_sided_frame) and one certified split at order 8:
# ḡ from the sweep (prop:fpchecks), γ1, γ2 from the Gram route, ā. R is the modulus of the tenth
# largest eigenvalue (eighth for n < 300), as in the figure's caption. Operators of
# bench/pseudospectra_ops.jl.
#
#   JULIA_NUM_THREADS=8 OPENBLAS_NUM_THREADS=2 julia --project=bench bench/decay_frame_svd.jl [op ...]
#
# Output: ~/ResearchData/KrylovPseudospectra_Data/pseudospectra/decay_frame_svd.<host>.csv
using RigorousPseudospectra
using LinearAlgebra, SparseArrays, Printf, Dates
const RP = RigorousPseudospectra
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "2")))
const OUT = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra")
const HOST = gethostname()
const NAMES = ["rdb200", "rdb800l", "rdb2048", "nos3", "olm1000", "qh1484", "grcar500", "kahan500",
    "davies200", "airy200", "orrsom200", "landau400", "hatano2000", "convdiff_cheb200"]

function main(names)
    path = joinpath(OUT, "decay_frame_svd.$(HOST).csv")
    io = open(path, "w")
    println(io, "operator,k,dimQ,gbar,g1,g2,abar,R,order,n")
    for nm in names
        o = PS_CATALOGUE[nm]()
        λ = o.n <= 6000 ? eigvals(Matrix(o.A)) : RP._ritz_leading(o.matvec, o.n, Float64; L = 200)
        a = sort(abs.(λ); rev = true)
        R = a[o.n < 300 ? 8 : 10]
        op = o.A === nothing ? RP.LinOp(o.matvec, o.adjoint, o.n; epsA = o.epsA) : RP.LinOp(o.A)
        t0 = time()
        nfail = 0
        for ks in 1:256
            2ks + 2 < o.n || break
            try
                Q, _ = RP.two_sided_frame(o.matvec, o.adjoint, o.n, R; ks, Leig = 200,
                    Lsv = min(o.n, 2ks + 60), T = op.T)
                size(Q, 2) >= o.n - 1 && break
                sc = RP.certify_split(op, Q; target = R, compression = :none, order = 8)
                println(io, join((nm, ks, sc.k, sc.gbar, sc.γ1, sc.γ2, sc.abar, R,
                    sc.far === nothing ? -1 : sc.far.m, o.n), ","))
            catch e
                nfail += 1
                println(io, join((nm, ks, -1, NaN, NaN, NaN, NaN, R, -1, o.n), ","))
            end
            flush(io)
        end
        @printf("%s n=%d R=%.6g done in %.1f s, %d failures\n", nm, o.n, R, time() - t0, nfail)
        flush(stdout)
    end
    close(io)
    println("wrote ", path)
end
main(isempty(ARGS) ? NAMES : ARGS)
