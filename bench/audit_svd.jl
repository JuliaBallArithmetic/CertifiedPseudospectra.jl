# sec:numaudit on the current pipeline: the gallery of bench/tri_gallery.jl (same matrices, same
# radii, same 96 points), each matrix taken as the operator A. Frame of def:Q by the depth search
# (choose_frame), certify_split with the compression certified for the counts, σ11 by one verified
# SVD per z, σ22 = |z| − ḡ. The certified floor of thm:assembly against dense σ_min(A − zI), and the
# exterior count of prop:count (cover of rem:cover, check_circle) against the dense count.
#
#   JULIA_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 julia --project=bench bench/audit_svd.jl [ntrials]

using RigorousPseudospectra
using LinearAlgebra, Random, Printf, Serialization
const RP = RigorousPseudospectra
include(joinpath(@__DIR__, "matrices.jl"))

function planted(n::Integer, nout::Integer; seed::Integer = 1, T = ComplexF64, scale = 5.0)
    Random.seed!(seed)
    A = randn(T, n, n) / sqrt(n)
    F = schur(A)
    Tm = Matrix(F.T)
    for i in 1:nout
        Tm[i, i] *= scale
    end
    return Matrix(F.Z) * Tm * Matrix(F.Z)'
end

function cases(ntr::Integer)
    out = NamedTuple[]
    for (nm, n, nout, seed) in [("planted40", 40, 3, 1), ("planted80", 80, 5, 2),
        ("planted150", 150, 4, 3), ("planted200", 200, 8, 4)]
        push!(out, (; name = nm, G = planted(n, nout; seed)))
    end
    for s in 1:ntr
        n = (40, 60, 80, 100, 120, 140)[1 + s % 6]
        push!(out, (; name = "randn$(n)_s$s", G = planted(n, 2 + s % 5; seed = 100 + s)))
    end
    push!(out, (; name = "grcar60", G = ComplexF64.(grcar(60))))
    push!(out, (; name = "grcar120", G = ComplexF64.(grcar(120))))
    push!(out, (; name = "normal64", G = ComplexF64.(normal_random(64))))
    push!(out, (; name = "two_clusters", G = ComplexF64.(two_clusters())))
    push!(out, (; name = "chain60", G = ComplexF64.(graded_chain(60))))
    Random.seed!(7)
    Gd = zeros(ComplexF64, 21, 21)
    for i in 1:18
        Gd[i, i] = 0.5
        i < 18 && (Gd[i, i + 1] = 1.0)
    end
    Gd[19, 19] = 3.0; Gd[20, 20] = -2.5; Gd[21, 21] = 2.0im
    U = qr(randn(ComplexF64, 21, 21)).Q
    push!(out, (; name = "defective21", G = Matrix(U) * Gd * Matrix(U)'))
    return out
end

function radii(G)
    a = sort(abs.(eigvals(G)); rev = true)
    out = Float64[]
    for j in (2, 4, 8)
        j < length(a) || continue
        a[j] > a[j + 1] * (1 + 1e-8) && push!(out, sqrt(a[j] * a[j + 1]))
    end
    isempty(out) && push!(out, sqrt(a[1] * a[end]))
    return unique(out)
end

le(a, b) = a <= b * (1 + 1e-10) + 1e-300

function main(ntr::Integer = 12)
    Random.seed!(20260915)
    nsig = 0; nbad = 0; ncase = 0; nerr = 0; ncover = 0; ncount = 0; nbadcount = 0
    worst = Inf
    rows = NamedTuple[]
    t0 = time()
    for cs in cases(ntr)
        A = cs.G
        n = size(A, 1)
        ev = eigvals(A)
        op = LinOp(A)
        Amul = x -> A * x
        Aadj = x -> A' * x
        for R in radii(A)
            ncase += 1
            row = try
                tf = @elapsed ((Q, fi) = RP.choose_frame(op, Amul, Aadj, R))
                ts = @elapsed (sc = certify_split(op, Q; target = R, compression = :full))
                zs = ComplexF64[]
                for ρ in (0.85, 1.0, 1.15, 1.6), t in 0:23
                    push!(zs, ρ * R * cis(2π * t / 24))
                end
                tz = @elapsed lo = [resolvent_floor(sc, z; method = :svd).floor for z in zs]
                tru = [minimum(svdvals(A - z * I)) for z in zs]
                for i in eachindex(zs)
                    nsig += 1
                    le(lo[i], tru[i]) || (nbad += 1;
                        @warn "above the truth" cs.name R z = zs[i] lo = lo[i] tru = tru[i])
                    lo[i] > 0 && (worst = min(worst, lo[i] / tru[i]))
                end
                tc = @elapsed ((cnt, okc, chk) = RP.count_exterior(sc, R; nθ = 256, maxdepth = 8,
                    method = :svd))
                dense = count(z -> abs(z) > R, ev)
                chk.ok && (ncover += 1)
                if okc && chk.ok && chk.region_ok
                    ncount += 1
                    cnt == dense || (nbadcount += 1; @warn "count mismatch" cs.name R cnt dense)
                end
                @printf("%-14s n=%4d R=%10.4g dimQ=%4d ḡ=%.3e (m=%d) γ1γ2=%.2e cover %s region %s count %s (dense %d) floor %.3e  %.1fs\n",
                    cs.name, n, R, sc.k, sc.gbar, sc.far === nothing ? -1 : sc.far.m,
                    sc.γ1 * sc.γ2, chk.ok, chk.region_ok, okc ? string(cnt) : "none", dense,
                    chk.floor, tf + ts + tz + tc)
                flush(stdout)
                (; cs.name, n, R, dimQ = sc.k, gbar = sc.gbar, m = sc.far === nothing ? -1 : sc.far.m,
                    g1g2 = sc.γ1 * sc.γ2, cover = chk.ok, region = chk.region_ok,
                    count = okc ? cnt : -1, dense, floor = chk.floor,
                    minratio = minimum([lo[i] / tru[i] for i in eachindex(zs) if lo[i] > 0]; init = Inf),
                    nbounded = count(>(0), lo), err = "")
            catch e
                nerr += 1
                @printf("%-14s n=%4d R=%10.4g : ERROR %s\n", cs.name, n, R, sprint(showerror, e)[1:min(end, 200)])
                flush(stdout)
                (; cs.name, n, R, err = sprint(showerror, e))
            end
            push!(rows, row)
        end
    end
    @printf("\n%d cases, %d errors; %d σ comparisons, %d above the truth; smallest ratio to truth %.3e\n",
        ncase, nerr, nsig, nbad, worst)
    @printf("%d covers passed; %d counts returned, %d wrong; wall %.1f s\n", ncover, ncount,
        nbadcount, time() - t0)
    out = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra",
        "audit_svd.$(gethostname()).jls")
    mkpath(dirname(out)); serialize(out, rows)
    println("rows serialised to $out")
end

main(length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 12)
