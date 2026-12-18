# Benchmarks

The experiments of the numerics section of the paper. They consume `CertifiedPseudospectra` and
BallArithmetic; none implements an algorithm of its own. `datadir.jl` says where they write: the
dataset directory `~/ResearchData/KrylovPseudospectra_Data/numerics/`, or the directory in the
environment variable `PSOUT`, with the subdirectories `data/`, `images/` and `logs/`. Each run
writes a record (CertifiedRecords, tab-separated)
`data/<script>.<configuration>.<commit>.<host>.tsv`, whose header names the script, the host, the
time, the commit of this package and whether its tree was clean, the Julia version and the Julia
and BLAS threads; every row carries the seconds since the start of the run and the copy of the
Manifest of the run saved beside the record. A record of the same commit and host is continued: a
row whose key is on record is not computed again. The frame each certificate reports is saved
with `save_certificate.jl` to `data/frames/<script>.<operator>.<method>.N<N>.<commit>.<host>.jld2`
(HDF5), and the figures go to `images/<script>.<name>.<commit>.<host>.{pdf,png}`. A driver that
reads another one's output takes its latest record for this host and names it in its header.

The matrices of Matrix Market and SuiteSparse are not in this repository: `fetch_matrices.jl`
downloads them into `~/ResearchData/KrylovPseudospectra_Data/matrices/` (or `MATDIR`) and checks
their SHA-256.

The drivers are run through `wrun` (wtools), which refuses an uncommitted script or tree and keeps
the log, with `--cmd 'julia +1.12 --project=bench'` (`bench/bz` for the BZ drivers).

| script | experiment | what it does |
|---|---|---|
| `reach_diagnostic.jl` | 1 | the necessary condition: least frame dimension from the dense singular values and eigenvalues |
| `ideal_sides.jl` | 2 | frames of right, left and two-sided dense singular vectors against the hypothesis, uncertified |
| `effective_frame.jl` | 3 | the certified ḡ against the dense ‖G22‖, the frame size found by doubling and bisection |
| `frame_exact_sv.jl` | 3 | ‖G22‖ for frames from bidiagonalisation and from dense singular vectors |
| `certify_feasible.jl` | 4 | the full certificate on the circle, with the count, where experiment 3 found ḡ < R |
| `dense_baseline.jl` | 4 | the direct dense certification at the radii of tab:cert: the cover of `count_exterior` with one `svdbox` of A − zI per point (`check_circle_direct`), and the count from one `verifyeigall` of A, beside the certificate's record |
| `paper_maps.jl` | 4 | the certified floor on a grid at a radius and frame given by experiment 4 |
| `bz/exp5_bz.jl` | 5 | the certificate and the isolation discs on the Belousov-Zhabotinsky operator, applied as two maps |
| `bz/paper_map_bz.jl`, `draw_bz_map.jl` | 5 | the certified floor on a grid for experiment 5, computed and drawn |
| `bz/build_timing.jl` | 5 | assembles and caches the Ulam matrices |
| `frame_example.jl` | sec:frame | ‖G22‖, γ1, γ2 for one-sided and two-sided frames on A = UΣV*, σ_i = 0.75^(i-1), over seeds, in floating point |
| `moment_bound.jl` | sec:lit | the bounds from the central moments of the squared singular values (Samuelson, Sharma-Kumar-Saini) against ḡ, on the frames of tab:gbar, in floating point |
| `sigma11_bounds.jl` | rem:vbdcond | lower bounds on σ_min(Ĝ − zI) on a circle: block diagonalisation, Henrici, Rump-Oishi and Oishi on the Schur form, against svdbox, with timings |
| `paper_tables.jl` | 1-5 | the numbers of the paper's tables, from the October CSV files, by the definitions in the captions (to become `paper/tables.jl`) |
| `sigma11_ro_blocksize.jl`, `sigma11_ro_recursive.jl` | rem:vbdcond | one-off explorations of 2026-12-15, kept as they were run; they read the frames of the October layout and write no record |

`pseudospectra_ops.jl` is the catalogue of operators, `matrices.jl` the gallery used by the tests,
`bz/bzcommon.jl` the BZ operator and its rounding constant. `REPLAY=1` makes
`certify_feasible.jl` and `effective_frame.jl` rebuild and save only the frames of their earlier
output.

The environments `bench/`, `bench/bz/` and `paper/` take this package from the checkout
(`[sources]`, `..` and `../..`), CertifiedRecords from GitHub at a pinned commit, and
BallArithmetic (0.4.1) and RigorousInvariantMeasures (0.4.0) from the registry. BallArithmetic
0.4.1 does not define `henrici_inverse_two_norm_bound`, so `sigma11_bounds.jl` stops at once under
it. The environments are resolved with Julia 1.12; BallArithmetic 0.4.1 does not precompile on
1.13. `test/test_reproducibility.jl` fails if any of their `[sources]` is neither a GitHub URL at a
full commit nor a path inside the repository, or if a driver writes under a scratch directory.
Instantiate them with `julia +1.12 --project=bench -e 'using Pkg; Pkg.instantiate()'`.
The experiments of the paper as they were run in October 2026 are on the branch
`reverse-ritz-paper-env` (tag `reverse-ritz-reproduce`), whose `bench/README.md` lists the commits
its environments pin.
