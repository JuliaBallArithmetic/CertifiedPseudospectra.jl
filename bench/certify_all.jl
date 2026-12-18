# Step 2 of the numerics: every configuration the dense diagnostic (bench/reach_diagnostic.jl)
# leaves open, certified, and the certificate compared with dense truth.
#
# For each operator and every gap radius R = sqrt(|λ_N||λ_{N+1}|) (N <= NMAX if given), K = #{σ_i(A) >= R};
# frames of def:Q (two_sided_frame) with ks in ceil.(K .* (1/2, 3/4, 1, 3/2)) singular vectors per
# side, skipped when N + 2ks > n/2. One far-block sweep of order 8 (every lower order comes with it,
# ḡ the least over them), σ11 by one verified SVD per point (method = :svd), σ22 = |z| - ḡ, the
# exterior by certify_exterior on 256 points of the circle. Dense references for n <= 2048:
# ‖G22‖ = ‖P⊥AP⊥‖ and the least σ_min(A - zI) over 64 points of the circle.
#
#   JULIA_NUM_THREADS=8 OPENBLAS_NUM_THREADS=24 julia --project=bench bench/certify_all.jl [names] [NMAX]
using RigorousPseudospectra, LinearAlgebra, Printf
include(joinpath(@__DIR__, "pseudospectra_ops.jl"))
BLAS.set_num_threads(parse(Int, get(ENV, "OPENBLAS_NUM_THREADS", "24")))

const HOST = readchomp(`hostname -s`)
const OUT = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra", "reach")
mkpath(OUT)
names = length(ARGS) >= 1 && !isempty(ARGS[1]) ? split(ARGS[1], ",") :
    ["davies200", "airy200", "orrsom200", "convdiff_cheb200", "rdb200", "nos3", "kahan500",
     "landau400", "grcar500", "rdb800l", "olm1000", "qh1484", "hatano2000", "rdb2048", "rdb5000"]
NMAX = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : typemax(Int)
DENSE_MAX = 2048
tag = length(ARGS) >= 1 && !isempty(ARGS[1]) ? "." * replace(ARGS[1], "," => "_") : ""

io = open(joinpath(OUT, "certify_all$(tag).$(HOST).csv"), "w")
println(io, "operator,n,N,R,K,ks,dimQ,order,gbar,normG22,gamma1,gamma2,cover_ok,region_ok,floor,",
    "dense_min_sigma,count,count_ok,discs_closed,ndiscs,t_frame,t_cert,t_ext,error")
for nm in names
    name = String(nm)
    o = ps_operator(name)
    op = LinOp(o.A)
    A = Matrix(o.A)
    n = size(A, 1)
    lam = sort(abs.(eigvals(A)); rev = true)
    s = svdvals(A)
    for N in 1:min(NMAX, n - 1)
        lam[N] > lam[N + 1] * (1 + 1e-9) || continue
        R = sqrt(lam[N] * lam[N + 1])
        K = count(>=(R), s)
        dmin = NaN   # dense reference on the circle, computed only once a cover has passed at R
        for ks in unique(max.(1, ceil.(Int, K .* (0.5, 0.75, 1.0, 1.5))))
            if N + 2ks > n ÷ 2
                @printf(io, "%s,%d,%d,%.17g,%d,%d,,,,,,,,,,%.6g,,,,,,,,frame above n/2\n",
                    name, n, N, R, K, ks, dmin)
                continue
            end
            row = try
                tf = @elapsed ((Q, _) = two_sided_frame(o.matvec, o.adjoint, n, R; ks, Leig = 200,
                    Lsv = min(n, 2ks + 60), T = op.T))
                tc = @elapsed (sc = certify_split(op, Q; order = 8, target = R, compression = :full))
                te = @elapsed (ext = certify_exterior(sc, R; nθ = 256, maxdepth = 8, nradii = 10,
                    method = :svd))
                g22 = NaN
                if n <= DENSE_MAX
                    Qo = Matrix(qr(Q).Q)[:, 1:size(Q, 2)]
                    P = I - Qo * Qo'
                    g22 = opnorm(P * A * P)
                end
                e = ext.exterior
                if e.ok && isnan(dmin) && n <= DENSE_MAX
                    dmin = minimum(minimum(svdvals(A - R * cis(2π * t / 64) * I)) for t in 0:63)
                end
                nclosed = count(d -> isfinite(d.radius), ext.discs)
                @sprintf("%s,%d,%d,%.17g,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%s,%s,%.6g,%.6g,%d,%s,%d,%d,%.2f,%.2f,%.2f,",
                    name, n, N, R, K, ks, sc.k, sc.far === nothing ? -1 : sc.far.m, sc.gbar, g22,
                    sc.γ1, sc.γ2, e.ok, e.region_ok, e.floor, dmin, ext.count,
                    ext.count == N, nclosed, length(ext.discs), tf, tc, te)
            catch err
                @sprintf("%s,%d,%d,%.17g,%d,%d,,,,,,,,,,%.6g,,,,,,,,%s", name, n, N, R, K, ks, dmin,
                    replace(sprint(showerror, err)[1:min(end, 80)], "," => ";", "\n" => " "))
            end
            println(io, row)
            flush(io)
        end
    end
    @printf("%s done\n", name)
end
close(io)
