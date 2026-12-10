# Benchmarks

The experiments of the numerics section of the paper. They consume `RigorousPseudospectra` and
BallArithmetic; none implements an algorithm of its own. Every output goes to
`~/ResearchData/KrylovPseudospectra_Data/pseudospectra/`, or to the directory in the environment
variable `PSOUT` (`datadir.jl`; with it set, the figures go to `$PSOUT/figures` instead of the
paper's), named
`<script>.<configuration>.<host>.<ext>`, and the frame each one reports is saved with
`save_certificate.jl` to `frames/<script>.<configuration>.N<N>.<host>.jld2` (HDF5).

| script | experiment | what it does |
|---|---|---|
| `reach_diagnostic.jl` | 1 | the necessary condition: least frame dimension from the dense singular values and eigenvalues |
| `ideal_sides.jl` | 2 | frames of right, left and two-sided dense singular vectors against the hypothesis, uncertified |
| `effective_frame.jl` | 3 | the certified ḡ against the dense ‖G22‖, the frame size found by doubling and bisection |
| `frame_exact_sv.jl` | 3 | ‖G22‖ for frames from bidiagonalisation and from dense singular vectors |
| `certify_feasible.jl` | 4 | the full certificate on the circle, with the count, where experiment 3 found ḡ < R |
| `paper_maps.jl` | 4 | the certified floor on a grid at a radius and frame given by experiment 4 |
| `bz/exp5_bz.jl` | 5 | the certificate and the isolation discs on the Belousov-Zhabotinsky operator, applied as two maps |
| `bz/paper_map_bz.jl`, `draw_bz_map.jl` | 5 | the certified floor on a grid for experiment 5, computed and drawn |
| `bz/build_timing.jl` | 5 | assembles and caches the Ulam matrices |

`pseudospectra_ops.jl` is the catalogue of operators, `matrices.jl` the gallery used by the tests,
`bz/bzcommon.jl` the BZ operator and its rounding constant. `REPLAY=1` makes
`certify_feasible.jl` and `effective_frame.jl` rebuild and save only the frames of their earlier
output.

## Reproducing the paper

This branch, `reverse-ritz-paper-env` (tag `reverse-ritz-reproduce`), is c1c6580 with the bench
environments pinned to the commits the paper's runs recorded in their logs
(`logs/rebuild.commits.nighthawk.txt` and `logs/bzfix.commits.nighthawk.txt` in the dataset):

| environment | used for | RigorousPseudospectra (this repository) | BallArithmetic | RigorousInvariantMeasures |
|---|---|---|---|---|
| `bench/` | Sections 6.1 to 6.4, and `draw_bz_map.jl` | d9cd05c | 386fdbf (v0.4.0) | not used |
| `bench/bz/` | Section 6.5 | c1c6580 | 386fdbf (v0.4.0) | ff173e7 |

The package carried the name RigorousPseudospectra at these commits; the repository is now
CertifiedPseudospectra.jl, and GitHub redirects the old URL. The runs used Julia 1.12.7, and the
manifests here were resolved under it; the third-party packages are those of a fresh resolve on
2026-12-10, not necessarily the versions of the runs. `draw_bz_map.jl` ran at c1c6580 and is pinned
here to d9cd05c with the rest of `bench/`; the two differ in `src/` only in the containment check of
the isolation discs, which drawing does not call.

```
julia +1.12 --project=bench    -e 'using Pkg; Pkg.instantiate()'
julia +1.12 --project=bench/bz -e 'using Pkg; Pkg.instantiate()'
```

then the drivers above, with the arguments and thread counts of `rebuild.sh.txt` (Sections 6.1 to
6.4) and `bzfix.sh.txt` (Section 6.5) in the dataset. Output goes to `PSOUT` or the default of
`datadir.jl`. Checked on 2026-12-10 on nighthawk: both environments instantiate and load, and
`ideal_sides.jl rdb200` reproduces its file in the dataset except the columns `g12` and `g21` at the
rows where they are below `3e-12`.
