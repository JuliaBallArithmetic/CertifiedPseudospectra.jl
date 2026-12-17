# CLAUDE.md

Guidance for Claude Code in this repository.

## What this is

The companion code of `~/Write/KrylovPseudospectra/main.tex` (Nisoli, *The reverse Ritz inclusion:
computable bounds on the pseudospectra of an operator by those of a finite-rank compression*,
arXiv:2610.30530). The
source is laid out by the sections of the paper and every docstring cites the labels it
implements; `implementation.md` is the label-by-label map, with every departure from the paper.
When the paper and the code disagree, the paper is the specification: change the code, or report
the place in the paper, never both silently.

## Layout

| file | paper |
|---|---|
| `src/twoblock.jl` | §2 `thm:assembly`, `prop:blockdom`, `eq:farshort`, `prop:complete`, `prop:count` covers, `prop:projector`, `cor:selfadj`, `cor:weyl` |
| `src/operator.jl` | `LinOp`, `eq:roundA` |
| `src/couplings.jl` | §3.3 `eq:gram`, `eq:alpha`, `prop:almostortho` factors |
| `src/farblock.jl` | §4 the sweep (`trace_sweep`) and `prop:fpchecks` (`certify_far_block`) |
| `src/frame.jl` | §5.1 `def:Q`, `rem:lanczos`, §5.3 depth search (floating point) |
| `src/splitting.jl` | §5 `certify_split`, `resolvent_floor`, `certify_exterior`, `certify_projector`, the compression through `verifyeigall`, entry points |
| `src/helper.jl` | uncertified floating-point estimates of a run's parameters |
| `src/dense/` | not part of the paper; the dense pseudospectra code moved from BallArithmetic's `src/pseudospectra` (contour enclosures, block and SVD-frame resolvent floors, pseudospectrum cells, the Sylvester resolvent bound, the Gram transform, `CertifScripts`), with `ext/DistributedExt.jl`, `test/dense/`, `docs/src/dense/` |
| `bench/` | the experiments of the numerics section, listed in `bench/README.md`; `matrices.jl` is the gallery the tests use |

## Rigor invariants

- A certified number is an outward-rounded ball quantity (BallArithmetic products and sums,
  `svdbox`) or an a priori bound evaluated with the directed rounding of `src/rounding.jl`. A
  Float64 quantity never enters a certificate unless it is enclosed first.
- Scalar directed rounding is round-to-nearest plus one `nextfloat`/`prevfloat`; it does not touch
  the hardware rounding mode, so it is safe inside threads. Do not use `setrounding` in this
  package.
- Every hypothesis is checked: `σ11σ22 > γ1γ2` before thm:assembly, `‖R2‖ < 1` before
  lem:neumann, `α < 1`, `D ∪ Γ ⊆ {|z| > ḡ}` for prop:count, the two checks of prop:fpchecks. A
  routine that cannot certify returns `ok = false` and a zero bound.
- γ1 and γ2 are kept separate; never replace them by their maximum.
- The false forms of the old code must not come back: the floor σ11σ22/(σ11+σ22+max γ) without a
  hypothesis, the localised radius ‖Ñ_{C_i,:}‖ + β₂ (the paper's is Σ_{j}‖Ñ_{C_iC_j}‖ + qβ₂), an
  ∞-norm slack used as a 2-norm one.
- In the paper's code (everything outside `src/dense/`), from BallArithmetic use only the ball
  types, ball products and sums, and `svdbox`. Its VBD (`schur_newton_vbd`, `miyajima_vbd`,
  `block_enclosure`), block Schur and projector routines are not called: the author considers
  them unreliable.
- `upper_bound_L2_opnorm` is rigorous (the least of Collatz, √(‖·‖₁‖·‖∞) and Frobenius on
  `upper_abs`, rounded up) but can be loose: on a wide n×256 Krylov frame it gave 5.34 against a
  true 1.325 (about √rank), which sank `certify_gap` (log 2026-07-28). Use it where any bound will
  do; where the size of the bound decides a certificate (couplings, γ), use `svd_bound_L2_opnorm`.
- In `Threads.@threads` loop bodies, declare `local` every accumulator whose name is also assigned
  outside the loop; otherwise the tasks share it (this happened once in `trace_sweep`).
- No Ulam operators as test cases or benchmarks.

## Commands

```bash
julia --project=. test/runtests.jl            # the test suite, about 75 s on one thread
julia --project=. -t 8 test/runtests.jl       # with the threaded sweep
```

Dependencies: BallArithmetic 0.4 (compat `0.4`; not registered yet, so `test/Project.toml` takes
it from GitHub through `[sources]`; never the local checkout), JLD2, and the standard libraries
LinearAlgebra, SparseArrays, Random; Distributed is a weak dependency (`ext/DistributedExt.jl`). The `bench/` environment adds CairoMakie and
CertifiedRecords and takes this package from the checkout (`[sources]`, `..`); every other source is a
GitHub URL at a full commit, which `test/test_reproducibility.jl` checks.

## Data

No data lives in this repository. The experiments write CertifiedRecords records into
`~/ResearchData/KrylovPseudospectra_Data/numerics` (`bench/datadir.jl`); the matrices of Matrix
Market and SuiteSparse are downloaded and checked against their SHA-256 by
`bench/fetch_matrices.jl` into `~/ResearchData/KrylovPseudospectra_Data/matrices`. `bench/mm_cache/`
was removed on 2026-12-17 (it is in the history); `bench/results/`, whose `*certified*` files were
produced by the old code through the false assembly (σ11σ22/(σ11+σ22+max γ) with no hypothesis
check) and are not certificates, is no longer in the tree.

No run uses an environment or an output directory under `~/scratch` or a session scratchpad: the
environments are `bench/`, `bench/bz/`, `bench/fpsweep/` and `paper/`, committed with their
manifests, and a run is started with `wrun` from a clean, committed tree (`PIPELINE`).
