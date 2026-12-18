"""
    CertifiedPseudospectra

Companion code of *The reverse Ritz inclusion: computable bounds on the pseudospectra of an
operator by those of a finite-rank compression* (I. Nisoli, arXiv:2610.30530). The source files
follow the sections of the paper; the docstrings cite its labels.
Everything that is not specific to the paper, the directed rounding, the norm bounds, the singular
value enclosures, the ball products and the eigenvalue inclusions (`verifyeigall`), is
BallArithmetic's.

    twoblock.jl      §2 thm:assembly, prop:blockdom, eq:farshort, prop:complete, prop:count
                     (circle and union covers), prop:projector, cor:selfadj, cor:weyl
    operator.jl      eq:roundA, the operator and its rounding model
    couplings.jl     §3.3 eq:gram; §2.5 α, the pencil and the factors of prop:almostortho
    farblock.jl      §4 eq:mincert, prop:ladder, eq:sweep, sec:fpsweep (eq:epsP, lem:onestep,
                     eq:FI, eq:Ft, eq:FIt, prop:fpchecks, rem:impl, alg:fpsweep)
    frame.jl         §5.1 def:Q (two-sided frame), §5.2 the depth search, the Lanczos frame
                     for Hermitian A (floating point)
    splitting.jl     §5 the certified splitting, the counts through verifyeigall and
                     lem:homotopy (§3.2), cor:agree, the gap, the self-adjoint case
    helper.jl        uncertified helpers: floating-point estimates of a run's parameters (the
                     radius, the frame size, the order of the sweep) before it is made
    dense/           the dense pseudospectra code that was BallArithmetic's `src/pseudospectra`:
                     contour enclosures, block and SVD-frame resolvent floors, pseudospectrum
                     cells, the Sylvester-based resolvent bound, and `CertifScripts`
"""
module CertifiedPseudospectra

using LinearAlgebra
using SparseArrays
using Random
using BallArithmetic
import IntervalArithmetic as IA

include("twoblock.jl")
include("operator.jl")
include("couplings.jl")
include("farblock.jl")
include("frame.jl")
include("splitting.jl")
include("helper.jl")

# The dense pseudospectra code, in BallArithmetic's include order. `check_enclosure` is
# BallArithmetic's, and `rigorous_contour.jl` adds its method for `Enclosure` to it.
import BallArithmetic: check_enclosure
include("dense/rigorous_contour.jl")
include("dense/block_resolvent_floor.jl")
include("dense/svd_frame_floor.jl")
include("dense/pseudospectrum_cells.jl")
include("dense/sylvester_resolvent_bound.jl")
include("dense/CertifScripts.jl")
include("dense/direct_cover.jl")

# The flag that says a result is proved, as BallArithmetic's `iscertified` reads it, and the
# name the flag had in BallArithmetic 0.3.0, which still resolves with a deprecation warning
# (BallArithmetic's `src/certified.jl` does the same for its own types).
for (T, old) in ((SylvesterResolventResult, :precomputation_success),
        (ParametricResolventResult, :success))
    @eval begin
        BallArithmetic.iscertified(result::$T) = getfield(result, :certified)
        @inline function Base.getproperty(result::$T, name::Symbol)
            name === $(QuoteNode(old)) &&
                return BallArithmetic._renamed_flag(result, $(QuoteNode(old)), :certified)
            return getfield(result, name)
        end
        Base.propertynames(result::$T, private::Bool) = private ?
                                                        (fieldnames($T)..., $(QuoteNode(old))) :
                                                        fieldnames($T)
    end
end

export assembly_floor, blockdom_floor, farshort_lo, inclusion_delta
export CircleCheck, CircleTrace, check_circle, union_boundary_arcs, projector_bound
export EigInterval, selfadj_enclosure, selfadj_count, weyl_pairing
export LinOp, FrameData, frame_data, frame_alpha, isometry_bounds, compression_ball
export epsP_up, etaP_up, onestep_up, trace_sweep, SweepSums, estimate_orders
export FarBlockCertificate, certify_far_block
export arnoldi, gkl, eigendirections, rrqr_frame, two_sided_frame, lanczos_frame, depth_search
export SplitCertificate, SchurCount, certify_split, sigma11_lo, sigma22_lo, distributed_sigma11, resolvent_floor
export pseudospectrum_outside, count_disc, count_exterior, count_union, certify_exterior
export certify_gap, ProjectorCertificate, certify_projector
export certify_selfadjoint, eig_intervals, coupling_hermitian
export helper_gaps, helper_diagnose

# The resolvent of a block triangular matrix through the similarity S(X) (dense/)
export SylvesterResolventResult, sylvester_resolvent_precompute
export NormEstimator, OneInfNorm, FrobeniusNorm
export DInverseEstimator, TriBacksub, NeumannOneInf, NeumannCollatz2
export CouplingEstimator, CouplingNone, CouplingARSolve, CouplingOffDirect
export ResolventBoundConfig, config_v1, config_v2, config_v3, config_v2p5
export ParametricResolventResult, parametric_resolvent_bound, SVDWarmStart
export estimate_2norm, find_optimal_split, compare_all_configs

# The direct dense certification of a circle, the baseline of bench/dense_baseline.jl (dense/)
export dense_sigma_min_lo, check_circle_direct

end
