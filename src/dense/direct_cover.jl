# checked: adaptive_arcs! -- it certifies the polygon through the samples with its own η rule, not the arcs of rem:cover; Isaia chose on 2026-12-18 that the baseline use the paper's cover, so this file adds no cover and only calls `_check_arcs`
#
# The direct dense certification of a circle, the baseline the numerics set beside the certificate:
# the arc cover of `check_circle` (rem:cover) applied to a certified lower bound on σ_min(A − zI)
# itself, formed by one verified SVD of the whole n × n matrix per point. Not part of the paper's
# method; it calls the paper's cover, `_check_arcs`, so that a comparison of the two differs only
# in the pointwise bound.

"""
    dense_sigma_min_lo(A, z) -> Float64

Certified lower bound on `σ_min(A − zI)` for every matrix of the ball matrix `A`, by one `svdbox`
of the whole `n × n` ball matrix `A − zI` (`svd_lower_bound_sigma_min`, with the method of
[`sigma11_lo`](@ref)), at `O(n³)` per `z`; rounded down to Float64. The point `z` is taken as
exact in the precision of `A`, as by `sigma11_lo`.
"""
function dense_sigma_min_lo(A::BallMatrix, z::Number)
    zc = convert(complex(real(eltype(mid(A)))), z)
    return _lo(svd_lower_bound_sigma_min(A - zc * I; method = SVD_METHOD))
end

"""
    check_circle_direct(σlo, c, r; nθ = 64, maxdepth = 6, evaluate = nothing, trace = nothing)
        -> CircleCheck

The arc cover of [`check_circle`](@ref) (rem:cover) with `σlo(z)`, a certified lower bound on
`σ_min(A − zI)` itself, in place of the two blocks of thm:assembly: the same initial arcs, the same
arc-wise lower bound `min(σlo(z_a), σlo(z_b)) − h` (`σ_min(A − zI)` is 1-Lipschitz in `z`, which is
the property the cover uses), the same test of every initial sample with no margin, the same
bisection and the same three reasons for stopping, with the hypothesis of thm:assembly replaced by
the positivity of that lower bound. `ok` means `σ_min(A − zI) > 0` was certified at every point of
the circle `|z − c| = r`; `floor` and `minσ11` are then the least arc-wise lower bound, a
certified lower bound on `σ_min(A − zI)` over the whole circle. `minσ22` is `Inf` and `region_ok`
true, since there is no far block; `region` is `:exterior` for `c = 0` and `:interior` otherwise.
`evaluate` and `trace` are those of `check_circle`; a trace records `Inf` for σ22.

With `z -> dense_sigma_min_lo(A, z)` as `σlo` this is the direct dense certification of the
circle; `bench/dense_baseline.jl` compares it with `count_exterior`.
"""
function check_circle_direct(σlo, c::Number, r::Real; nθ::Int = 64, maxdepth::Int = 6,
        evaluate = nothing, trace::Union{Nothing, CircleTrace} = nothing)
    c, r = _circle_args(c, r)
    if trace !== nothing
        trace.center, trace.radius = c, r
    end
    ok, floor, nev, m11, m22, reason = _check_arcs(σlo, z -> Inf, 0.0, 0.0, 0.0, c, r,
        [(0.0, 2π)]; nθ, maxdepth, evaluate, trace, pass = (l, _) -> (l, l > 0))
    region = iszero(c) ? :exterior : :interior
    return CircleCheck(c, r, ok, true, region, ok ? floor : 0.0, nev, m11, m22, reason)
end
