# API - The Reverse Ritz Inclusion

The routines of `src/*.jl`, the companion code of I. Nisoli, *The reverse Ritz inclusion:
computable bounds on the pseudospectra of an operator by those of a finite-rank compression*,
[arXiv:2610.30530](https://arxiv.org/abs/2610.30530), one section per source file in the order of
the paper. The docstrings cite the paper's labels; `implementation.md` in the repository maps the
labels to the code.

```@meta
CurrentModule = CertifiedPseudospectra
```

```@docs
CertifiedPseudospectra
```

## The two-block bound, contours and the self-adjoint corollaries (§2)

```@docs
assembly_floor
blockdom_floor
farshort_lo
inclusion_delta
CircleCheck
check_circle
_sample_offset
CircleTrace
union_boundary_arcs
projector_bound
EigInterval
selfadj_enclosure
selfadj_count
weyl_pairing
```

## The operator and its rounding model (eq:roundA)

```@docs
LinOp
```

## The frame and the couplings (§3.3)

```@docs
FrameData
frame_data
frame_alpha
isometry_bounds
compression_ball
```

## The far block (§4)

```@docs
epsP_up
etaP_up
onestep_up
trace_sweep
SweepSums
estimate_orders
FarBlockCertificate
certify_far_block
```

## Building the frame, in floating point (§5.1, §5.2)

```@docs
arnoldi
gkl
eigendirections
rrqr_frame
two_sided_frame
lanczos_frame
depth_search
```

## The certified splitting and the entry points (§5)

```@docs
SplitCertificate
SchurCount
certify_split
sigma11_lo
sigma22_lo
distributed_sigma11
resolvent_floor
pseudospectrum_outside
count_disc
count_exterior
count_union
certify_exterior
certify_gap
ProjectorCertificate
certify_projector
certify_selfadjoint
eig_intervals
coupling_hermitian
```

## Floating-point estimates of the parameters of a run

```@docs
helper_gaps
helper_diagnose
```

## Internal steps

The functions the routines above are built from, by source file; they are not exported.

### The operator and its rounding model

```@docs
CertifiedPseudospectra._stencil_width
CertifiedPseudospectra._max_colsum_up
CertifiedPseudospectra.apply_cols
CertifiedPseudospectra.norm_lower
```

### The frame and the couplings

```@docs
CertifiedPseudospectra.isometry_affine
CertifiedPseudospectra._tall_norm_up
```

### The far block

```@docs
CertifiedPseudospectra.F_up
CertifiedPseudospectra.I_up
CertifiedPseudospectra.FPCheckData
CertifiedPseudospectra.check_ii
CertifiedPseudospectra.check_iF
CertifiedPseudospectra.check_iI
CertifiedPseudospectra.least_a
CertifiedPseudospectra.least_g
CertifiedPseudospectra.norm2x2_up
```

### The certified splitting

```@docs
CertifiedPseudospectra._ritz_leading
CertifiedPseudospectra._has_counts
CertifiedPseudospectra._comps
```
