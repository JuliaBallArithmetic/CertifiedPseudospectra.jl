# rem:cover: the distance between an evaluated sample point and the exact point of the circle at
# its angle, bounded by `_sample_offset` (interval cos and sin), against the distance computed in
# 512-bit BigFloat; and the closing angle 2π − Float64(2π) of `_twopi_gap`.
using Test, CertifiedPseudospectra
const _CP = CertifiedPseudospectra

@testset "rem:cover: sample offsets and the closing gap" begin
    setprecision(BigFloat, 512) do
        for (c, r) in ((0.0 + 0.0im, 1.0), (0.3 + 0.7im, 0.25), (-2.0 + 1e-3im, 1e-6),
                       (1.0 + 0.0im, 8.4e-7))
            for θ in (0.0, 0.1, 1.0, 2.5, π / 2, Float64(2π) - 1e-3, Float64(2π))
                z = c + r * cis(θ)
                d = _CP._sample_offset(c, r, θ, z)
                exact = Complex{BigFloat}(c) + BigFloat(r) * cis(BigFloat(θ))
                @test abs(Complex{BigFloat}(z) - exact) <= d
                @test d <= 1e-14 * (abs(c) + r) + 1e-300
            end
        end
        g = _CP._twopi_gap()
        @test 0 < 2 * BigFloat(π) - BigFloat(Float64(2π)) <= g <= 1e-15
    end
end
