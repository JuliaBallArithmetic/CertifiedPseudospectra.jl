# The numerics of "The reverse Ritz inclusion"

The output of the experiments of the numerics section of I. Nisoli, *The reverse Ritz inclusion:
computable bounds on the pseudospectra of an operator by those of a finite-rank compression*,
arXiv:2610.30530, as written by the drivers of CertifiedPseudospectra.jl
(https://github.com/JuliaBallArithmetic/CertifiedPseudospectra.jl). `PIPELINE` in that repository
lists the drivers in the order they run and what each writes; `production.sh` runs them.

Every file is named after the driver that wrote it, its configuration, the commit of
CertifiedPseudospectra.jl it was run from, and the machine:
`<driver>.<configuration>.<commit>.<host>.<ext>`.

- `data/`: the records, tab-separated, one per run of a driver and configuration. The lines
  starting with `#` name the driver, the host, the date, the commit and whether its tree was
  clean, the Julia version, the Julia and BLAS threads and the parameters; every row carries the
  seconds since the start of the run and the name of the Manifest of the run, which is beside the
  record (`*.Manifest.toml`). Every floating-point number is written in full (shortest round-trip
  form). `*.jls` are the grids of the maps (Julia `Serialization`), `tables.*.tex` the rows of the
  paper's tables.
- `frames/`: tar archives of the frames each certificate reports (`*.jld2`, HDF5 written by JLD2),
  one series per driver and operator; each `.jld2` names the record it belongs to.
- `images/`: the figures.
- `logs/`: the logs of `wrun`, one per run: the first line records the script, the commit, the
  host, the thread variables and the date, the last the wall time and the exit status.

The matrices of Matrix Market and SuiteSparse are not included: `bench/fetch_matrices.jl`
downloads them from their sources and checks their SHA-256.

`MANIFEST.sha256`, at the root of the dataset, holds the SHA-256 of the files listed below, by
their path in the dataset; `sha256sum -c MANIFEST.sha256`, run at the root, checks them.
