## numerics/: the rerun of December 2026

This version of the dataset adds the directory `numerics/`: the output of a rerun of the
experiments of the numerics section by CertifiedPseudospectra.jl (the renamed
RigorousPseudospectra.jl, https://github.com/JuliaBallArithmetic/CertifiedPseudospectra.jl) at
commit `bddf603`, whose package code is that of version 0.2.0, with BallArithmetic.jl 0.4.2 and
RigorousInvariantMeasures.jl 0.4.1, run on `nighthawk` on 2026-12-18 by `production.sh`; and the
rows of the paper's tables and its first figure computed from it by `paper/tables.jl` and
`paper/figures.jl` at commit `54a31ca`.
`numerics/README.md` describes its layout and lists its files and the header of every record, and
`MANIFEST.sha256` at the root holds the SHA-256 of every file under `numerics/`.

The operator `rdb5000` was not rerun: its rows in the tables of the paper come from the run of
October 2026 described above. Every file of the previous version other than this README is
unchanged.
