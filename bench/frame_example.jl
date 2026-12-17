# The example of Section sec:frame of the paper (and of Section sec:discussion, γ1γ2 = 7.0e-4):
# A = U Σ V* with U, V Haar-random unitary of size n = 200 and σ_i = 0.75^(i-1), at R = 0.15 and
# k_s = #{i : σ_i >= R} = 7. Three frames by two_sided_frame (Definition def:Q): the Arnoldi
# eigendirections of modulus > R with the k_s right singular vectors (sides = :right), with the k_s
# left ones (:left), and with both (:both). For each, ‖G22‖ = ‖P⊥ A P⊥‖, γ1 = ‖G12‖ = ‖Q* A P⊥‖,
# γ2 = ‖G21‖ = ‖P⊥ A Q‖ and γ1γ2, with Q the frame orthonormalised once more by a QR and the norms
# formed densely in floating point: a measurement, not a certificate. Beside them σ_{k_s+1},
# σ_{k_s+1}σ_1 and σ_{k_s+1}^2, which Proposition prop:frame compares with.
#
# The paper does not record the seed of its run; this driver draws U and V from
# MersenneTwister(seed) for each seed in SEEDS (default 1:10), so that the spread over seeds is on
# record beside any one of them.
#
# Record (datadir.jl): data/frame_example.all.<commit>.<host>.tsv, one row per seed and frame,
# every float in full; a seed already on record at this commit is not computed again.
#
#   wrun bench/frame_example.jl                          (wrun --cmd 'julia +1.12 --project=bench')
using CertifiedPseudospectra, LinearAlgebra, Random, Printf
include(joinpath(@__DIR__, "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const SEEDS = eval(Meta.parse(get(ENV, "SEEDS", "1:10")))
const n, R, ρ = 200, 0.15, 0.75

"A Haar-random unitary matrix of size n: the Q of a QR of a complex Gaussian, columns rephased."
function haar_unitary(rng, n)
    F = qr(randn(rng, ComplexF64, n, n))
    return Matrix(F.Q) * Diagonal(sign.(diag(F.R)))
end

σ = ρ .^ (0:(n - 1))
ks = count(>=(R), σ)
rec = start_record(SCRIPT, "all", ["seed", "frame", "n", "R", "ks", "neig", "dimQ", "normG22", "gamma1",
    "gamma2", "gamma1gamma2", "sigma_ks1", "sigma_ks1_sigma1", "sigma_ks1_sq"];
    n, R, rho = ρ, ks, seeds = string(SEEDS))
done = Set(first.(recorded_keys(rec.file, "seed")))
for seed in SEEDS
    string(seed) in done && (println("seed $seed: on record"); continue)
    rng = MersenneTwister(seed)
    U, V = haar_unitary(rng, n), haar_unitary(rng, n)
    A = U * Diagonal(σ) * V'
    for sides in (:right, :left, :both)
        Q0, info = two_sided_frame(x -> A * x, x -> A' * x, n, R; ks, sides, T = ComplexF64)
        d = size(Q0, 2)
        Q = Matrix(qr(Q0).Q)[:, 1:d]
        P = I - Q * Q'
        g22, g1, g2 = opnorm(P * A * P), opnorm(Q' * A * P), opnorm(P * A * Q)
        append_row(rec, Any[seed, string(sides), n, R, ks, info.neig, d, g22, g1, g2, g1 * g2,
            σ[ks + 1], σ[ks + 1] * σ[1], σ[ks + 1]^2])
        @printf("seed %2d %-5s neig %d dimQ %3d  ‖G22‖ %.3e  γ1 %.3e  γ2 %.3e  γ1γ2 %.3e\n",
            seed, sides, info.neig, d, g22, g1, g2, g1 * g2)
    end
end
println("record ", rec.file)
