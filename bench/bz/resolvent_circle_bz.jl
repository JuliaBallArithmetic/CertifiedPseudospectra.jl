# A certified bound on the resolvent of the coarse operator of the power-spectrum paper on the unit
# circle, restricted to the functions of zero mean V, at the frequencies of the residual route of
# PowerSpectrumExperiments.jl/scripts/certify_correlations_bz.jl.
#
# The operator is L̃ = π N_ξ π L on 2^LOG2K Ulam cells, N_ξ the uniform noise of support
# ξ = SF/2^LOG2KF with reflecting boundary, as RIM's `UlamProjectedUniformKernelReflecting`, and L
# RIM's interval Ulam matrix of `BZ()`. The certificate is the one of exp5_bz.jl (frame, split at
# order 8, resolvent_floor with method :svd), with compression :split instead of :full so that
# the enclosure of G11 that gives the count in the disc below is certified, for the floating-point operator
# A = N∘mid(L), with bzcommon.jl's rounding constant and the kernel's γ_P in place of the
# periodic block scheme's γ_{2l+2}: |fl(Nv) − Nv| ≤ γ_P N|v| entrywise (RIM's docstring of
# UlamProjectedUniformKernel), ‖N‖₂ ≤ 1 since N is nonnegative with unit row and column sums.
#
# STATEMENTS NOT YET CHECKED (derived in the session of 2026-10-23):
#  1. ρ ≥ ‖L̃ − A‖₂ for every matrix in the interval enclosure, with ρ = √(‖E‖₁‖E‖_∞), E the
#     entrywise bound on |L − mid(L)|; so ‖(L̃ − z)⁻¹‖₂ ≤ 1/(floor(z) − ρ) when floor(z) > ρ.
#  2. The eigenvalue 1 is excluded by the disc D = D(1, r): if the hypothesis of prop:count holds on
#     ∂D with floor − ρ > 0, A and L̃ have the same number of eigenvalues in D (homotopy along the
#     segment A + t(L̃ − A), as in the proof of prop:count), and G11 has one there. Since 𝟙ᵀL̃ = 𝟙ᵀ,
#     the characteristic polynomial of L̃ is that of L̃|_V times (λ − 1), so L̃|_V has no eigenvalue
#     in D; (L̃|_V − w)⁻¹ is analytic on the closed disc and, by the maximum principle, bounded on D
#     by its supremum on ∂D, which is at most 1/(min_{∂D} floor − ρ).
#  3. ‖(I − zL̃)⁻¹|_V‖ = ‖(L̃|_V − w)⁻¹‖ for |z| = 1, w = 1/z; A is real, so z and z̄ give the same.
#  5. ROUTE=project replaces 2: the certificate is for B = ΠAΠ, Π = I − 𝟙𝟙ᵀ/K the orthogonal
#     projector onto V, applied as x ↦ fl(x − fl(Σx)/K), so the frame lies in V and its G11 has no
#     eigenvalue 1. Since 𝟙ᵀL̃ = 𝟙ᵀ, ΠL̃Π is block diagonal on V ⊕ span 𝟙, L̃|_V on V and 0 on 𝟙, so
#     σ_min(ΠL̃Π − z) = min(σ_min((L̃ − z)|_V), |z|), and ‖ΠL̃Π − ΠAΠ‖₂ ≤ ρ; on |z| = 1 the floor of B
#     minus ρ bounds σ_min((L̃ − z)|_V) from below, with no disc. Rounding: with K a power of 2,
#     ‖fl(Πx) − Πx‖₂ ≤ ε_Π‖x‖₂, ε_Π = γ_{K−1}(1 + u) + u, and for fl(Π fl(A fl(Πx)))
#     η_B = ‖A‖ε_Π + η(1 + ε_Π) + ε_Π(1 + ε_Π)(‖A‖ + η), ‖A‖ ≤ ‖L‖₂.
#  4. In L¹: (I − zL̃)⁻¹ = I + z(I − zL̃)⁻¹L̃ on V, so ‖(I − zL̃)⁻¹|_V‖_{L¹} ≤ 1 + R₂ ‖L̃‖_{L¹→L²},
#     with ‖·‖_{L²→L¹} ≤ 1 on [0, 1] and ‖L̃‖_{L¹→L²} = √K max_j ‖L̃ e_j‖₂ on Ulam coefficients.
#
#   julia -t 16 --project=<PowerSpectrumExperiments.jl>/scripts/resolvent \
#       bench/bz/resolvent_circle_bz.jl LOG2K LOG2KF SF NOMEGA TARGET KS...
#   with ROUTE=disc (the default, statement 2) or ROUTE=project (statement 5) in the environment.

include(joinpath(@__DIR__, "bzcommon.jl"))
using Dates
import RigorousInvariantMeasures: opnormbound, L1, L2, Linf, ⊕₊, ⊗₊, ⊖₋, ⊘₊, infinite_sum_norms

const SCRIPT = splitext(basename(@__FILE__))[1]
const HOST = gethostname()
const DATASET = joinpath(homedir(), "ResearchData", "PowerSpectrum_Data")
mkpath(joinpath(DATASET, "data")); mkpath(joinpath(DATASET, "logs"))

const LOG2K, LOG2KF, SF, NOMEGA = parse.(Int, ARGS[1:4])
const TARGET = parse(Float64, ARGS[5])
const KSLIST = parse.(Int, ARGS[6:end])
const k = 2^LOG2K
const ξ = SF // 2^LOG2KF
const ROUTE = get(ENV, "ROUTE", "disc")
ROUTE in ("disc", "project") || error("ROUTE must be disc or project, got $ROUTE")
const TAG = @sprintf("xi%.4e_Kc2pow%d_n%d", Float64(ξ), LOG2K, NOMEGA) * (ROUTE == "disc" ? "" : "_project")
const LOG = joinpath(DATASET, "logs", "$SCRIPT.$TAG.$HOST.log")
say(msg) = (println(msg); open(io -> println(io, "$(now())  $msg"), LOG, "a"))
say("bench/bz/$SCRIPT.jl  commit $(readchomp(`git -C $(@__DIR__) describe --always --dirty`))  " *
    "host $HOST  threads $(Threads.nthreads())  ξ = $ξ  K = 2^$LOG2K  target $TARGET  ks $KSLIST  route $ROUTE")

# --- the operator ----------------------------------------------------------------------------------
B = RIM.Ulam(k)
t_asm = @elapsed (Li = RIM.DiscretizedOperator(B, RIM.BZ()).L)
L = SparseMatrixCSC(Li.m, Li.n, copy(Li.colptr), copy(Li.rowval), Float64.(mid.(Li.nzval)))
E = SparseMatrixCSC(Li.m, Li.n, copy(Li.colptr), copy(Li.rowval),
    [IntervalArithmetic.mag(x - IntervalArithmetic.interval(m)) for (x, m) in zip(Li.nzval, L.nzval)])
Lt = sparse(transpose(L))
Ks = [RIM.UlamProjectedUniformKernelReflecting(B, ξ) for _ in 1:Threads.maxthreadid()]
N!(v) = RIM.mul!(Ks[Threads.threadid()], v)
Amul(x) = N!(L * Vector{Float64}(x))
Aadj(x) = Lt * N!(copy(Vector{Float64}(x)))

# the adjoint applies N for Nᵀ: check that the computed columns of N are those of a symmetric matrix
Ncols = map(1:k) do j
    e = zeros(k); e[j] = 1.0
    sparse(N!(e))
end
Nsp = reduce(hcat, Ncols)
Nsp == sparse(transpose(Nsp)) || error("the computed kernel matrix is not symmetric")

w = stencil_width(L)
u = eps(Float64) / 2
γ(m) = (m * u) / (1 - m * u)
εL = sqrt(Float64(w)) * γ(w)
normL = sqrt(opnormbound(L1, L) ⊗₊ opnormbound(Linf, L))
γP = RIM.gamma(Float64, RIM.nonzero_per_row(Ks[1]))
η = nextfloat(normL * (εL + γP * (1 + εL)), 8)
ρ = sqrt(opnormbound(L1, E) ⊗₊ opnormbound(Linf, E))
op = RP.LinOp(Amul, Aadj, k; epsA = 0.0, etaA = η)
Π(x) = (y = Vector{Float64}(x); y .- sum(y) / k)
Bmul(x) = Π(Amul(Π(x)))
Badj(x) = Π(Aadj(Π(x)))
εΠ = nextfloat(γ(k - 1) * (1 + u) + u, 4)
ηB = nextfloat(normL * εΠ + η * (1 + εΠ) + εΠ * (1 + εΠ) * (normL + η), 8)
Fmul, Fadj, opF = ROUTE == "disc" ? (Amul, Aadj, op) :
    (Bmul, Badj, RP.LinOp(Bmul, Badj, k; epsA = 0.0, etaA = ηB))
say(@sprintf("ε_Π = %.3e, η_B = %.3e", εΠ, ηB))
say(@sprintf("assembled in %.1f s; w = %d, ‖L‖₂ ≤ %.6g, γ_P = %.3e, η = %.3e, ρ = %.3e",
    t_asm, w, normL, γP, η, ρ))

# --- ‖L̃‖_{L¹→L²} over the interval enclosure --------------------------------------------------------
col12 = zeros(k)
t12 = @elapsed Threads.@threads for j in 1:k
    v = fill(IntervalArithmetic.interval(0.0), k)
    for p in Li.colptr[j]:(Li.colptr[j + 1] - 1)
        v[Li.rowval[p]] = Li.nzval[p]
    end
    col12[j] = opnormbound(L2, RIM.mul!(RIM.UlamProjectedUniformKernelReflecting(B, ξ), v))
end
l12 = sqrt(Float64(k, RoundUp)) ⊗₊ maximum(col12)
say(@sprintf("‖L̃‖_{L¹→L²} ≤ %.6g (%.1f s)", l12, t12))

# --- the baseline: the sum of the norms of the powers of L̃ on V, in L¹ ------------------------------
normsfile = joinpath(DATASET, "data", "certify_correlations_bz.xi$(@sprintf("%.4e", Float64(ξ)))_" *
    "Kc2pow$(LOG2K)_Kf2pow$(LOG2KF)_n$(NOMEGA).norms.$HOST.csv")
# the coarse column is padded with NaN past its last power; ‖L̃ⁿ‖₁ ≤ 1 since L̃ is a Markov matrix
ΣC = isfile(normsfile) ? infinite_sum_norms(min.(filter(isfinite, parse.(Float64,
    [split(x, ',')[2] for x in readlines(normsfile)[2:end]])), 1.0)) : NaN
say(@sprintf("baseline Σ_n ‖L̃ⁿ|_V‖₁ = %.6g from %s", ΣC, basename(normsfile)))

# --- the eigenvalues near 1, to place the disc --------------------------------------------------------
lam = RP._ritz_leading(Fmul, k, Float64; L = 300)
dist = sort(abs.(lam .- 1))
say(@sprintf("Ritz values: nearest to 1 at distance %.3e, next at %.4f; leading moduli %s", dist[1],
    dist[2], join((@sprintf("%.4f", abs(x)) for x in lam[sortperm(abs.(lam); rev = true)][1:6]), ", ")))

# --- the certificate ------------------------------------------------------------------------------------
ωs = range(0, π; length = NOMEGA)
res = nothing
for ks in KSLIST
    t_f = @elapsed ((Q, _) = RP.two_sided_frame(Fmul, Fadj, k, TARGET; ks, Leig = 200,
        Lsv = min(k, 2max(ks, 1) + 60), T = Float64))
    t_s = @elapsed (sc = RP.certify_split(opF, Q; order = 8, target = TARGET, compression = :split))
    say(@sprintf("ks = %d: dim Q = %d, α ≤ %.3e, ḡ ≤ %.6g, γ1 ≤ %.4g, γ2 ≤ %.4g (frame %.1f s, split %.1f s)",
        ks, sc.k, sc.α, sc.gbar, sc.γ1, sc.γ2, t_f, t_s))
    sc.gbar < 1 || continue
    if ROUTE == "project"
        fl = zeros(NOMEGA)
        t_p = @elapsed Threads.@threads for i in 1:NOMEGA
            fl[i] = RP.resolvent_floor(sc, cis(ωs[i]); method = :svd).floor
        end
        ok = all(>(ρ), fl)
        say(@sprintf("   %d points; floor min %.4e max %.4e; all above ρ: %s (%.1f s)",
            NOMEGA, minimum(fl), maximum(fl), ok, t_p))
        if ok
            global res = (; ks, sc, r = 0.0, fl, inD = falses(NOMEGA))
            break
        end
        continue
    end
    r = min(dist[2] / 2, (1 - sc.gbar) / 2)
    t_d = @elapsed ((cnt, okc, chk) = RP.count_disc(sc, 1.0, r; nθ = 64, maxdepth = 64, method = :svd))
    say(@sprintf("   disc about 1 of radius %.4g: hypothesis %s, region %s, count %d, min floor on ∂D %.4e (%s, %.1f s)",
        r, chk.ok, chk.region_ok, okc ? cnt : -1, chk.floor, chk.reason, t_d))
    say(string("   enclosure of G11 certified: ", RP._has_counts(sc), "; components within 2r of 1: ",
        join((@sprintf("(%.6f%+.6fi, radius %.3e, count %d)", real(C.center), imag(C.center),
            C.radius, C.count) for C in RP._comps(sc) if abs(C.center - 1) < 2r), " ")))
    fl = zeros(NOMEGA)
    t_p = @elapsed Threads.@threads for i in 1:NOMEGA
        z = cis(ωs[i])
        fl[i] = abs(z - 1) < r ? chk.floor : RP.resolvent_floor(sc, z; method = :svd).floor
    end
    inD = abs.(cis.(ωs) .- 1) .< r
    ok = okc && cnt == 1 && chk.floor > ρ && all(>(ρ), fl)
    say(@sprintf("   %d points, %d inside D; floor min %.4e max %.4e; all above ρ: %s (%.1f s)",
        NOMEGA, count(inD), minimum(fl), maximum(fl), ok, t_p))
    if ok
        global res = (; ks, sc, r, fl, inD)
        break
    end
end
res === nothing && (say("no frame in $KSLIST certified every point"); exit(1))

R2 = [1.0 ⊘₊ (f ⊖₋ ρ) for f in res.fl]
RL1 = [1.0 ⊕₊ l12 ⊗₊ x for x in R2]
out = joinpath(DATASET, "data", "$SCRIPT.$TAG.$HOST.csv")
open(out, "w") do io
    println(io, "omega,floor,in_disc,resolvent_L2,resolvent_L1")
    for i in 1:NOMEGA
        @printf(io, "%.17e,%.17e,%d,%.17e,%.17e\n", ωs[i], res.fl[i], res.inD[i], R2[i], RL1[i])
    end
end
say(@sprintf("ks = %d, dim Q = %d: ‖(I − zL̃)⁻¹|_V‖₂ ≤ %.6g … %.6g, in L¹ ≤ %.6g … %.6g (baseline %.6g)",
    res.ks, res.sc.k, minimum(R2), maximum(R2), minimum(RL1), maximum(RL1), ΣC))
say("wrote $out")
