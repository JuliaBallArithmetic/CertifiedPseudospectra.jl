# Implementation map: the papers label by label

The package implements I. Nisoli, *The reverse Ritz inclusion: computable bounds on the
pseudospectra of an operator by those of a finite-rank compression*, arXiv:2610.30530. This part maps every label of §2 to §5 to the code in `src/*.jl` (the layer in
`src/dense/` is mapped in the two sections below), and records every place where the code does
something the paper does not say, or does not do something the paper says. Section numbers shift
between drafts; labels do not. The map is of the release 0.1.0, with BallArithmetic 0.4.

Conventions of the code:

- A **certified** number is either the endpoint of an outward-rounded ball quantity (BallArithmetic
  ball products and sums, `svd_bounds` and the norm bounds built on it) or an a priori bound
  evaluated with BallArithmetic's directed-rounding scalars (`add_up`, `sub_down`, `mul_up`,
  `div_down`, `sqrt_up`, `abs_down`, `pow_up`, `sum_up`, `dist_down`, ..., with `unit_roundoff`,
  `subnormal_min` and `gamma_bound` for `γ_ℓ`, complex `γ_{ℓ+2}`). For Float64 these are
  RoundingEmulator's, which do not change the hardware rounding mode and are safe inside threads.
  The package defines no rounding helpers of its own. No Float64 quantity enters a certificate
  without being enclosed first.
- **Lower bounds** (σ11, σ22, floors, δ) and **upper bounds** (γ1, γ2, ḡ, ā, α, norms, radii) are
  kept in their direction; every formula of §2 is monotone in its arguments in the direction
  that keeps the output a bound, and that is used, not assumed (comments at each function).
- A function that cannot certify says so (`ok = false`, `certified = false`, `count = -1`) and
  returns a zero lower bound or an infinite upper bound; none returns a positive lower bound
  without its hypothesis checked. The exception is `frame_data`, which throws when `α < 1` is not
  certified.
- From BallArithmetic are used: the ball types and their products and sums; the norm bounds
  `upper_bound_L2_opnorm` (the least of the Collatz, interpolation and Frobenius bounds and, with
  `svd = true`, the upper end of `svd_bound_L2_opnorm`), `upper_bound_frobenius`,
  `svd_bound_L2_opnorm`, `svd_lower_bound_sigma_min`; the eigenvalue inclusions `verifyeigall` with
  `inclusion_discs`, `eigencount_in_disc`, `eigencount_outside`, `overlap_components`, `ball_hull`.
  `svdbox` is not called directly; it is reached through `svd_bounds`, and the pinned `svdbox`
  has no `apply_vbd` keyword. Where the theorem is named, it is
  `SVD_METHOD = :miyajima2014_thm10_weyl` (`src/couplings.jl`): `sigma11_lo` and
  `coupling = :direct`. The calls `upper_bound_L2_opnorm(...; svd = true)` (α, the Gram norm of
  eq:gram, `s_Q`, the `‖G‖` of `η_α`, `ρ`) use `svdbox`'s `:auto`, which by BallArithmetic's
  docstring selects Theorem 10 on an exact input and Theorem 10 with the Weyl widening on a ball
  with a radius. The norm bounds of the package's own are `norm2x2_up` (`src/farblock.jl`) and
  `_tall_norm_up` (`src/couplings.jl`). BallArithmetic's VBD, block Schur and projector routines
  are not called.

## Files

| file | paper |
|---|---|
| `src/CertifiedPseudospectra.jl` | module, includes and exports; the file-to-section index in its docstring |
| `src/twoblock.jl` | §2 `thm:assembly`, `prop:blockdom`, `eq:farshort`, `prop:complete`, `prop:count` and `rem:cover` (circle and union covers), `prop:projector` (the formula), `cor:selfadj`, `cor:weyl` |
| `src/operator.jl` | `eq:roundA`: the operator and its rounding model |
| `src/couplings.jl` | §3.3 `eq:gram`; §2.5 `eq:alpha`; the pencil and the factors of `prop:almostortho` |
| `src/farblock.jl` | §4 `eq:mincert`, `eq:interp`, `eq:interpt`, `prop:ladder`, `eq:sweep`, §4.3 `sec:fpsweep` (`eq:epsP`, `eq:normbound`, `lem:onestep`, `eq:FI`, `eq:Ft`, `eq:FIt`, `prop:fpchecks`, `rem:impl`, `alg:fpsweep`) |
| `src/frame.jl` | §5.1 `def:Q`, §5.2 `sec:depth`, `lanczos_frame` (floating point) |
| `src/splitting.jl` | §3.2 `sec:compression` (σ11 and the inclusions); §3.2 `lem:homotopy`, `eq:etaalpha`; §5 (opening), `cor:agree`, the gap (`prop:count`, count one); `prop:projector`; the self-adjoint pipeline; entry points |
| `src/helper.jl` | uncertified floating-point estimates of a run's parameters (radius, frame size, order of the sweep); nothing certified calls it; not in the paper |

## §2 The two-block bound (`src/twoblock.jl`, `src/splitting.jl`, `src/couplings.jl`)

| label | code | notes |
|---|---|---|
| `eq:invcrit` | not code | the bounds of §2 are applied to matrices and to the far block through its norm |
| `thm:assembly`, `eq:assembly` | `assembly_floor(σ11, σ22, γ1, γ2)` | returns `(0, false)` unless `σ11σ22 − γ1γ2 > 0` is certified (product of lower bounds rounded down, product of upper bounds rounded up); γ1, γ2 separate |
| `rem:counterexample` | test `rem:counterexample` in `test/runtests.jl` | `[1 1; 1 1]`, `e1`, `z = 0` and `[1 1; 1 0]`, `e1`, `z = φ` give no bound |
| `prop:blockdom`, `eq:blockdom` | `blockdom_floor` | `τ = max(γ1/σ11, γ2/σ22)`; `resolvent_floor` reports it separately and takes the larger of the two valid floors |
| `lem:far`, `eq:farshort` | `farshort_lo(z, ḡ)`, `sigma22_lo(sc, z)` | |
| `prop:complete`, `eq:incl` | `inclusion_delta`, `pseudospectrum_outside(sc, ε, R)`; pointwise `resolvent_floor`, `pseudospectrum_outside(sc, z)` | δ uses a lower bound of `R − ḡ`, δ being increasing in it |
| `prop:count` | `check_circle`, `count_disc`, `count_exterior`, `count_union`, `union_boundary_arcs` | `D ∪ Γ ⊆ {|z| > ḡ}` is checked (`region_ok`). The count of G11 is read off the inclusions of `verifyeigall` on the midpoint of G (`inclusion_discs`; `eigencount_in_disc`, `eigencount_outside`) and transferred to G11 by `lem:homotopy` (`_transfers`). For a union of discs only the arcs of each circle that can lie on the boundary of the union are checked; skipped arcs are strictly inside another disc with a margin far above the rounding of the geometry; a pair of discs neither certified overlapping nor certified apart makes the call fail |
| `rem:cover` | `_check_arcs` (called by `check_circle`) | arcs between samples get `h = rΔθ/2` plus `δ = 8u(|c| + r)` for the error of the computed sample point; every initial sample is tested first with no margin; failing arcs are bisected; `reason` is `:point_fails`, `:maxdepth` or `:not_refinable`, the three outcomes of the remark. Default `maxdepth = 6`; `bench/certify_feasible.jl` passes 64, the cap of `sec:numerics` |
| `cor:agree` | `certify_exterior(sc, R)` | isolation discs: for each component of the inclusions outside R, the first radius of a geometric sequence of `nradii` radii at which `count_disc` returns the component's count; discs pairwise disjoint and inside `{|z| > R}`, both rechecked with directed rounding after construction; the disc counts must sum to the exterior count |
| `rem:radii` | not code | |
| `prop:projector`, `eq:projector` | `certify_projector(sc, c, r; region)`, `projector_bound` | `bound = r M M₀ max(γ1, γ2)` since `|Γ|/2π = r`, with `M = 1/floor` and `M₀ = 1/min(minσ11, minσ22)` read off the same arc cover as the counts (`check.floor`, `check.minσ11`, `check.minσ22`), so both hold on the whole contour; `gap = bound`. `count`, the dimension of `ran P₀`, from the inclusions as in `count_disc`, or `-1`. For the exterior region `P = I − P_in` and `‖P‖ ≤ 1 + rM`. No basis of `ran P₀` is returned (see "Not done") |
| `rem:projcontour` | not code | the test `prop:projector` in `test/runtests.jl` sweeps the radius from the one `certify_exterior` returns to the largest the hypothesis allows |
| `cor:selfadj` | `selfadj_enclosure`, `selfadj_count`, `eig_intervals`, `coupling_hermitian`, `certify_selfadjoint` | (i) as a union of intervals with the quadratic radii `ρ±`; (ii) counts on `[x1, x2]`, negative side through `−A`; γ̄ = min(γ1, γ2) (both bound the same number for `A = A*`). `eig_intervals`: components of the `verifyeigall` inclusions of Ĝ, each surrounded by a circle on which `σ11 > etaG` is certified, so that `lem:homotopy` gives the count of G11 |
| `cor:weyl` | `weyl_pairing` | ordered eigenvalues of G11 located by cumulative counts of disjoint intervals; the radius used is `γ̄`, not the sharper `2γ̄²/(δ_i + (δ_i² + 4γ̄²)^{1/2})` of the corollary (see "Not done") |
| (Remark `rem:lanczos` until 2026-12-11, no longer in the paper) | `lanczos_frame`, `certify_selfadjoint` | the frame is not re-orthonormalised; γ̄ comes from the Gram bound on the frame computed |
| `eq:ress`, `prop:essfloor` | not code | |
| `sec:almostortho`, `eq:alpha` | `frame_alpha` | `α` = `upper_bound_L2_opnorm(Mq − I; svd = true)`, the least of several bounds as the paper says; `frame_data` throws unless `α < 1` |
| `prop:almostortho`, `eq:alphacond` | `isometry_bounds`, `sigma11_lo` | `σ11 = σ̃11/(1 + α)`, `γ_i/√(1 − α)`; `assembly_floor` applied to these is `eq:alphacond`, the two factors multiplying to `(1+α)/(1−α)` |

## §3 The small blocks

### §3.1 `thm:svdbox`

No file of its own. Every singular value enclosure is BallArithmetic's `svd_bounds`, through
`svd_lower_bound_sigma_min` (σ11), `svd_bound_L2_opnorm` (`coupling = :direct`) and
`upper_bound_L2_opnorm(...; svd = true)` (all other spectral norms); see the conventions for which
theorem each one names. The midpoint-plus-Weyl-widening of the paragraph after the theorem is
BallArithmetic's `:miyajima2014_thm10_weyl`; its implementation was not checked for this map.

| label | code | notes |
|---|---|---|
| `thm:svdbox` | `sigma11_lo`, `_tall_norm_up`, `frame_alpha`, `frame_data`, `certify_split` (through BallArithmetic) | |
| `rem:rumptrunc` | not code | |

### §3.2 The compression (`src/splitting.jl`)

| label | code | notes |
|---|---|---|
| `sec:compression` (σ11) | `sigma11_lo(sc, z)` | one `svd_lower_bound_sigma_min` of the ball pencil `G − zM`, `G ⊇ Q*AQ`, `M ⊇ Q*Q`, per `z`, divided by `1 + α` (`prop:almostortho`); `method = :svd` is the only method |
| `sec:compression` (the counts) | `certify_split(...; compression = :full)`, `_comps`, `_has_counts` | `verifyeigall` on the midpoint of G made complex (`_complex_ball`), at its default: Theorem 2.2 of Rump (2022), falling back to the Schur frame with the recursion of step 6 (`:rump2022aschurstep6`); `inclusion_discs` returns Theorem 2.2's discs when the spectrum is covered and the Gershgorin discs of the transformed matrix otherwise. Components by `overlap_components`, hulls by `ball_hull` |
| `lem:homotopy`, `eq:etaalpha` | `certify_split` (`etaG`), `_transfers`, `_transfer_circle` | `etaG = η_α + ρ`, `η_α` with `‖G‖` by `upper_bound_L2_opnorm(G; svd = true)`, `ρ` by the same on `rad(G)`; a count read off Ĝ is used only where the cover's `minσ11 > etaG` |
| `rem:vbdcond` | not code | the block-diagonalising route the remark describes is not in the package |

### §3.3 The couplings (`src/couplings.jl`)

`frame_data(op, Q)`: `α ≥ ‖I − Q*Q‖` (`frame_alpha`: ball Gram, `upper_bound_L2_opnorm(Mq − I;
svd = true)`); `G̃`, `M`; `γ2_Q ≥ ‖P⊥AQ‖`, `γ1_Q ≥ ‖Q*AP⊥‖`, `s_Q ≥ ‖Q*AQ‖`. `P⊥` is the
orthogonal projector onto `(ran Q)^⊥`; since `P⊥ = P⊥(I − QQ*)` and `‖P⊥‖ ≤ 1`,
`‖P⊥AQ‖ ≤ ‖(I − QQ*)AQ‖`, which is formed in ball arithmetic without the inverse of `Q*Q`.

| label | code | notes |
|---|---|---|
| `eq:gram` | `_tall_norm_up(C, :gram)` | `γ² = ‖C*C‖` with the Gram as a ball product, its norm by `upper_bound_L2_opnorm(...; svd = true)`, square root rounded upward; the minimum with `upper_bound_frobenius(C)` is taken (`coupling = :gram`, default) |
| `thm:svdbox` on `C`, `D` (sec:coupling) | `_tall_norm_up(C, :direct)` | `svd_bound_L2_opnorm(C; method = SVD_METHOD)`, minimum with the Frobenius bound; only the norm is returned, not the other singular values the section mentions |

- stored matrix (`LinOp(A)`, dense or `SparseMatrixCSC`): `AQ`, `A*Q` as ball products;
- matrix-free (`LinOp(Amul, Aadj, n; epsA)`): `X = fl(AQ)`; each column of `X − AQ` has norm
  `≤ ε_A‖A‖‖q_i‖ + η_A`, so every bound is returned as `c0 + c1·a` (valid when `‖A‖ ≤ a`), as
  `prop:fpchecks` needs; after the far block certifies `ā`, the bounds are evaluated at `ā` and the
  entries of `G̃` get the extra radius `√(1+α)(ε_A ā‖Q‖_F + √k η_A)` (`compression_ball`).

The isometry values are `γ_i = γ_{i,Q}/√(1 − α)` and `‖G11‖ ≤ s_Q/(1 − α)` (`isometry_bounds`).

### Precision (departure, 2026-12-05)

The paper's numerics are Float64. A stored `BallMatrix` of another precision (`BigFloat`) is
accepted: `LinOp(A::BallMatrix)` keeps it, and `frame_data` forms `Q*AQ`, `Q*Q` and the couplings
(eq:gram, eq:alpha) by ball products in that precision, with the frame converted to it. The far
block of §4 is not: the sweep and prop:fpchecks are Float64, so for such a matrix `certify_split`
needs `far_bound = (ḡ, ā)` from the caller, any certified `ḡ ≥ ‖G22‖` and `ā ≥ ‖A‖` (one
rigorous SVD of `(I − QQ*)A(I − QQ*)` bounds `‖G22‖`, since `P⊥ = P⊥(I − QQ*)`). Scalar bounds
remain Float64; an input of another precision is converted up when it is an upper bound and down
when it is a lower bound (`_hi`, `_lo` in `twoblock.jl`), and the discs of `verifyeigall` become
Float64 discs that contain them (`_ball64`). Test: `test/test_generic_precision.jl`.

## §4 The far block (`src/farblock.jl`, `src/operator.jl`)

| label | code | notes |
|---|---|---|
| `sec:lit`, `prop:floor`, `rem:positive`, `prop:gelfand` | not code | |
| `prop:ladder`, `eq:ladder` | `F_up`, `certify_far_block` | every order `t ≤ m` is a certificate on its own; the least passing one is kept |
| `eq:sweep` | `trace_sweep` | canonical basis; chain `x_0 = e_j`, `x_1 = fl(Bx_0)`, `x_2 = fl(B*x_1)`, ...; for every order `t ≤ m`, `Σ_j ‖x_t‖²` is the value of `tr H^t`, so one run gives all orders `t = 1..m`, even and odd |
| `eq:interp` | `I_up(S, εB, ηB)`, `check_iI` | from the first vectors of the chains |
| `eq:interpt` | `I_up(S, t, εB, ηB, g)`, in `certify_far_block` (`gbar_interp_order`) | column sums and accumulated row sums at every order of the chain (`N1s`, `Ninfs`) |
| `eq:mincert` | `certify_far_block` | the least `ḡ` over the trace half and the interpolation half at every order (`passed`, `tpass`) |
| `rem:powerHS` | not code | |
| `rem:ballfails` | `trace_sweep` | no enclosure is propagated through the sweep |
| `eq:roundA` | `LinOp` fields `epsA`, `etaA` | stored: `ε_A = √w γ_w`, `w` the largest number of nonzeros in a row or column (`n` if dense); matrix-free: `epsA` supplied by the caller (required keyword) |
| `eq:epsP` | `epsP_up(α, n, k, T)` | the paper's formula with `u_ℓ = γ_ℓ` (complex `γ_{ℓ+2}`) |
| `eq:normbound` | `trace_sweep` | `ν = √(ŝ/(1 − γ_n) + 2nη)` rounded upward; the ℓ¹ norm by `ŝ₁/(1 − γ_{n+2}) + nη` |
| `lem:onestep` | `onestep_up` | `ε_B` as in the paper, the larger of the constants for `B` and `B*` |
| `eq:FI`, `eq:Ft` | `F_up` | from the sums `Γ[s,s'] = Σ_j ν_{j,s}ν_{j,s'}` and `Σ_j ν_{j,s}`, `s, s' ≤ m` (O(m²) scalars) accumulated with upward rounding; the docstrings cite `eq:Ft` and `eq:FIt` for the order-`t` forms and `eq:FI` for the first order |
| `eq:FIt` | `I_up(S, t, ...)` | `δ_{j,t}` through `νmax` and `Σν` |
| `prop:fpchecks` | `check_ii`, `check_iF`, `check_iI`, `least_a`, `least_g` | (ii) by the closed form of the norm of a nonnegative 2×2 matrix, rounded upward (`norm2x2_up`); bisection in `ā` for each `ḡ`, then in `ḡ`; every order `t ≤ m` and the interpolation half are tried, the least passing `ḡ` is returned (`eq:mincert`) |
| `rem:impl` | `certify_far_block`, `estimate_orders`, `_predicted_gbar`, `_choose_order` | one power of two `c` for the whole sweep (the operator `cA`), chosen so that the least estimate `v_t`, `t ≤ m`, lies in `[1, 2)`; the estimates from 8 Gaussian vectors after 8 warm-up applications; with `order = :auto` the order is the least `t` whose prediction `v_t(n − k)^{1/2t}` clears `target` with a margin `order_tol`; `ḡ/c`, `ā/c` at the end |
| `alg:fpsweep` | `certify_far_block` | order `m` given (`order = m`) or chosen as in `rem:impl`; the paper fixes `m = 8` in `sec:numerics` |

The absolute (underflow) terms, which the paper names in `sec:fpsweep` and omits from the displayed
formulas other than `eq:normbound`, are carried: `‖fl(Ay) − Ay‖ ≤ ε_A‖A‖‖y‖ + η_A`,
`‖fl(P⊥y) − P⊥y‖ ≤ ε_P‖y‖ + η_P` (`etaP_up`), propagated through `lem:onestep` (`η_B`), `eq:FI`,
`eq:FIt` and the norm bounds. For a matrix-free operator `etaA` defaults to 0.

Threads: blocks of columns are tasks of `Threads.@threads`, each with its own accumulators
(declared `local`; a shared accumulator was a bug found during development and fixed), combined
with upward rounding at the end; BLAS is set to one thread during the sweep when more than one
task runs. The user's `Amul`/`Aadj` must be safe to call from several threads.

## §5 The certified splitting (`src/frame.jl`, `src/splitting.jl`)

| label | code | notes |
|---|---|---|
| `def:Q`, `sec:frame` | `two_sided_frame`, `eigendirections`, `gkl`, `rrqr_frame` | Arnoldi eigendirections with `|θ| > R` (for a real operator, real and imaginary parts), right and left Ritz singular vectors of Golub-Kahan-Lanczos, then a rank-revealing factorisation: column-pivoted QR with `|R_ii| < droptol|R_11|` dropped (default `droptol = 1e-8`), or `method = :svd` or `:qlp`; `sides = :right/:left` for the one-sided rows of the table of `sec:frame` |
| `prop:frame` | not code | its last claim gives `dmin` in `helper_diagnose` (uncertified) |
| §5, opening paragraph (the four numbers) | `SplitCertificate`, `certify_split` | the four numbers: `gbar` (§4, or `far_bound`), `γ1`, `γ2`, and σ11 through `sigma11_lo` |
| `prop:count` with count one (the paper's former `cor:gap`, removed) | `certify_gap(sc, R)` | `certified` requires the exterior cover, `region_ok` and an exterior count of 1; the isolation discs of `cor:agree` are reported (`isolated`) but not required |
| `sec:depth` | `depth_search` (`src/frame.jl`) | from `ks = 0`, then from `#{σ_i ≥ R}`, doubled (clamped at `kmax`) and bisected back, first until `ḡ < R` and then until the cover completes; the caller supplies the trial (frame, certified `ḡ`, cover). `bench/effective_frame.jl` and `bench/certify_feasible.jl` carry their own copy of the loop with a single condition |
| `rem:twice`, `rem:limits` | not code | the cap on `dim Q` is the bench scripts' `ksmax` |
| `rem:nokrylov` | the declines | `α < 1` (`frame_data` throws); `prop:fpchecks` (`far.ok`); the cover (`check.ok`); the inclusions (`_has_counts`, `eigencount_*` returning `ok = false`); `minσ11 > etaG` (`_transfers`) |

Entry points (matrix-free signature `(Amul, Aadj, n; kwargs...)` and dense wrappers):
`certify_split`, `certify_gap`, `certify_exterior`, `certify_projector`, `certify_selfadjoint`,
`pseudospectrum_outside`, `resolvent_floor`.

## Not done

- `cor:weyl` is implemented with the radius `γ̄`; the sharper
  `2γ̄²/(δ_i + (δ_i² + 4γ̄²)^{1/2}) ≤ min(γ̄, γ̄²/δ_i)` of the corollary is not.
- A basis of `ran P₀` (`prop:projector`: "the range of P₀ is Q ran P_{G11}"): `certify_projector`
  returns the bound, `‖P‖` and the dimension, no basis.
- The sweep fallback for the couplings of an implicit `Q` (`sec:coupling`): `frame_data` needs
  the columns of `Q`.
- BigFloat: the certified path is Float64/ComplexF64 only (`assembly_floor` and the other §2
  formulas convert their arguments to Float64; the sweep's constants use `unit_roundoff(Float64)`
  and `subnormal_min(Float64)`).

## The Gauss paper: `src/dense/` label by label

`src/dense/CertifScripts.jl` is the validated linear algebra of I. Nisoli, *Certified spectral
approximation of transfer operators and the Gauss map*, arXiv:2602.19435, its section
`sec:validated-linalg`. The operator, its truncation and the truncation budget
(`sec:gkw-hardy`, `sec:gkw-certified`, `thm:one-sided-approxs`, `lem:proj-controls-eval`) are
GKWExperiments.jl's, which calls the routines below; they are not mapped here. The labels are
those of the source of the paper; statement numbers are not given.

| label | statement | code |
|---|---|---|
| `eq:schur-approx`, `eq:schur-defects` | `AQ = QT + R`; `δ = ‖I − Q*Q‖`, `r_sch = ‖AQ − QT‖`, `C_A = ‖A‖` | `compute_schur_and_error`, `_schur_defects`: `errF ≥ ‖Z*Z − I‖₂` in ball arithmetic. `r_sch` and `C_A` are not computed: `errT ≥ ‖Z T Z* − A‖₂` is formed directly, which is `‖E‖` of `eq:S0-def` |
| `eq:S0-def` | `S₀ = QTQ*`, `E = A − S₀` | `errT` of `compute_schur_and_error` bounds `‖E‖` for every matrix of the ball `A` |
| `lem:schur-defect-to-E` | `‖E‖ ≤ r_sch√(1+δ) + C_A δ`; `eq:Q-cond` | `eq:Q-cond` is `norm_Z ≥ √(1+δ)` and `norm_Z_inv ≥ (1−δ)^{-1/2}` in `_schur_defects`. The bound on `‖E‖` is not used, since `‖E‖` is bounded directly |
| `lem:resolvent-bridge-S0` | Neumann series: `‖(zI−A)⁻¹‖ ≤ ‖(zI−S₀)⁻¹‖/(1−α)` | the second step of `schur_to_original_resolvent_defects`, `R₀/(1 − R₀ e)` |
| `lem:resolvent-S0-via-T` | `‖(zI−S₀)⁻¹‖ ≤ κ(Q)²‖(zI−T)⁻¹‖` | **not used**: the statement fails for a `Q` that is not unitary (`Q = √1.001·I`, `T = diag(1000, 0)`, `z = 1001`: `κ(Q) = 1`, `‖(zI−T)⁻¹‖ = 1`, `zI − S₀` singular). `schur_to_original_resolvent_defects` uses in its place `‖(zI−S₀)⁻¹‖ ≤ R/(1 − δ − R|z|δ)` for `R|z|δ < 1 − δ`, proved in its docstring |
| `thm:schur-to-resolvent-generic` | `eq:final-schur-resolvent` | `schur_to_original_resolvent_defects`, with the statement above in place of `lem:resolvent-S0-via-T`; `bound_res_original` takes the smaller of it and `schur_to_original_resolvent` (Lemma 5.1 of Blumenthal, Nisoli and Taylor-Crush, arXiv:2507.09021) |
| `thm:rump-svd` | Rump (2011), Thm. 3.1, singular value enclosure | BallArithmetic's `svdbox`, called on `T − zI` by `_evaluate_sample` |
| `lem:block-weyl`, `rem:block-splitting-enters` | `σ_min(zI−T) ≥ min(σ_min(zI−T₁₁), σ_min(zI−T₂₂)) − ‖T₁₂‖` | **not in `src/dense/`**. GKWExperiments' scripts (`scripts/test_ordschur_center_svd.jl`) form a block estimate in Float64 |
| `lem:sigmin-lipschitz-2` | `σ_min(zI−A)` is 1-Lipschitz in `z` | used in `bound_resolvent_schur` and `circle_resolvent_bound` (stated in their docstrings) |
| `prop:triangular-circle` | equispaced samples on the circle, `s* = min s_ℓ − Δ_m` with the chord `Δ_m = 2ρ sin(π/2m)` | **not implemented as stated.** `bound_resolvent_schur` bounds the resolvent on the polygon through the samples, `l2pseudo/(1 − η)`, each side `[z_a, z_b]` accepted when `|z_b − z_a|/σ_a ≤ η`; `circle_resolvent_bound` carries a polygon bound `M` to the circle, `M/(1 − M h)` with `h = polygon_sagitta(circle)` |
| `rem:adaptive-sampling` | adaptive refinement of the samples | `adaptive_arcs!` (bisection of the sides of the inscribed polygon) |
| `subsec:contour-suprema` | the three-step workflow for `M_Γ(A)` | `run_certification`: `compute_schur_and_error`, `adaptive_arcs!`, then `bound_resolvent_schur` and `bound_res_original`. Its `resolvent_original` is the bound on the polygon; `circle_resolvent_bound` is not applied by `run_certification` |
| `subsec:proj-split-schur-ord`, `lem:proj-triangle-split`, `eq:proj-bound-schur`, `eq:proj-bound-ord` | projector error through the Schur and the reordering defects | **not in `src/dense/`**. BallArithmetic's `spectral_projector_error_bound` (`src/eigenvalues/ordschur_ball.jl`) bounds `‖P_A − Q P_T̃ Q*‖` in one step, `r·M_A·(δ + ε·M_T̃·√(1+δ))`, derived in its docstring |

Routines of `CertifScripts` that no statement of the Gauss paper covers: the polynomial helpers
(`poly_from_roots`, `polyconv`, `_polynomial_matrix`, the `polynomial` keyword of
`compute_schur_and_error`), the
Ogita-refined samplers (`run_certification_ogita`, `dowork_ogita`, `dowork_ogita_bigfloat`), the
parametric Sylvester route (`run_certification_parametric`, `dowork_parametric`,
`ResolventBoundConfig`, `config_v1` to `config_v3`), the Gram-weighted norm (`gram_transform`),
and the snapshot and worker machinery.

## The BNTC paper: `src/dense/` label by label

A. Blumenthal, I. Nisoli and T. Taylor-Crush, *A pseudospectral approach to rigorous numerical
estimation of resonances of transfer operators*, arXiv:2507.09021, accepted in Found. Comput. Math. Its code is
[ExperimentsPseudospectra.jl](https://github.com/orkolorko/ExperimentsPseudospectra.jl), from which
the adaptive driver of `CertifScripts` descends. Labels are those of the source; numbers are those of arXiv v2, the
same as in the journal version, except that equations (26) to (29) of arXiv v2 are (5.3) to (5.6)
there.

| label (number) | statement | code |
|---|---|---|
| `prop:approxSchur5` (Lemma 5.1) | with `M = Z T Z* + E_M` (26), `I = Z Z* + E_Z` (27), `‖E_M‖, ‖E_Z‖ ≤ ϵ`, `‖Z‖, ‖Z⁻¹‖ ≤ 1 + ϵ` and (28) `2ϵ(1+ϵ)² r_T(z) max{1, \|z\|} < 1/2`: (29) `r_M ≤ 2(1+ϵ)² r_T/(1 − 2ϵ(1+ϵ)² r_T)` | `schur_to_original_resolvent`, (28) checked with `zmax = \|centre\| + radius`, `Inf` when it fails; used by `bound_res_original` (`method = :bntc` and `:best`) |
| `lem:classicalResolv5` (Lemma 5.3) | `r_{B+E} ≤ r_B/(1 − ‖E‖ r_B)` | the second step of `schur_to_original_resolvent_defects` has this form |
| `thm:rumpsvd` (Proposition 5.5, Rump 2011 Thm. 3.1) and Corollary 5.6 | singular value enclosure; `‖B⁻¹‖ ≤ 1/θ` | BallArithmetic's `svdbox`, called by `_evaluate_sample`; `_sigma_fields` takes `1/σ_min` only when the lower end is positive |
| `lem:meshingSVD5` (Lemma 5.7) | `r_B ≤ C_ξ` on an `η`-dense `ξ ⊂ γ`, `η < 1/C_ξ` ⇒ `r_B ≤ C_ξ/(1 − η C_ξ)` on `γ` | `adaptive_arcs!` and `bound_resolvent_schur`, `l2pseudo/(1 − η)`, on the polygon through the samples (the code bisects chords; Section 5.3 of the paper speaks of arcs of the circle) |
| `lemma:normPerron` (Lemma 5.8, Rump 2011 §3) | Collatz-type bound of `‖B‖₂` | BallArithmetic's `collatz_upper_bound_L2_opnorm`, inside `upper_bound_L2_opnorm`, used by the BigFloat path of `compute_schur_and_error`; the Float64 path uses `svd_bound_L2_opnorm` |
| `lem:finDimResolvents4` (Lemma 4.10) and Section 4.3, `‖B‖_{ℓ¹} ≤ √n ‖B‖_{ℓ²}` | the resolvent in the weighted norm from the finite-dimensional one | the caller's `Cbound` in `bound_res_original`; the maximum with `\|z\|⁻¹` of Lemma 4.10 is not taken in `src/dense/` |
| `prop:approxSchurToHouseholder5` (Proposition 5.2) | `‖T‖ ≤ C₀`, `δ₀ ≥ 4ϵ(ϵ + C₀(1+ϵ)²)(1+ϵ)²`, … ⇒ `r_M ≤ 4(1+ϵ)² δ₀⁻¹` | **not implemented** |

The Galerkin matrices of Section 4.3 (`build_matrix_arnold`, `build_matrix_blaschke`), the
truncation bounds of Section 3 and the tables of Theorems 4.6 and 4.8 are ExperimentsPseudospectra's.
The routines of `CertifScripts` not covered by the Gauss section above are not covered here
either.
