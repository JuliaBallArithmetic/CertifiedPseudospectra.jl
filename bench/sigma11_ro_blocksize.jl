# Rump-Oishi 2024 (rump_oishi_2024_triangular_bound) on the Schur factor T − zI at fixed block sizes
# m, carried to Ĝ by schur_to_original_resolvent_defects, against svdbox(Ĝ − zI): the ratio and the
# time per point, at 16 points of the circle, on four matrices, and at four of the points the block
# size that gives the best bound.
#
# Provenance: this script was first run from the session scratchpad on 2026-12-15, uncommitted, in
# two versions (m in 1, 2, 4, 8, 16, 32, k÷2; and m in k−8, k−4, k−2, k−1 with the best m); the
# numbers reported in the project thread that day came from those runs and have no committed code
# behind them. It is committed here so that it is not lost, with the two lists of m as the modes
# SMALL and LARGE; it has not been run from this commit.
#
#   MODE=small|large OPENBLAS_NUM_THREADS=1 julia +1.12 --project=bench bench/sigma11_ro_blocksize.jl
using CertifiedPseudospectra, BallArithmetic, LinearAlgebra, JLD2, Printf
using CertifiedPseudospectra: CertifScripts
include(joinpath(@__DIR__, "matrices.jl"))
BLAS.set_num_threads(1)
F = expanduser("~/ResearchData/KrylovPseudospectra_Data/pseudospectra/reach/frames")
ld(f) = jldopen(joinpath(F, f)) do d; (ComplexF64.(d["G11/mid"]), Float64(d["meta/R"])); end
cases = [("grcar_k64", ComplexF64.(grcar(64,3)), 1.2*opnorm(grcar(64,3))),
  ("airy k61", ld("certify_feasible.airy200.qr.N32.nighthawk.jld2")...),
  ("orrsom k69", ld("certify_feasible.orrsom200.qr.N7.nighthawk.jld2")...),
  ("grcar500 k173", ld("effective_frame.grcar500.qr.N250.nighthawk.jld2")...)]
for (name, M, r) in cases
  k = size(M,1); G = BallMatrix(M); zs = [r*cis(2π*j/16) for j in 0:15]
  tS = @elapsed (S, eF, eT, _, _) = CertifScripts.compute_schur_and_error(G)
  T = Matrix{ComplexF64}(S.T)
  sh(z) = (C = copy(T); R = zeros(k,k); for i in 1:k; b = Ball(C[i,i]) - Ball(z); C[i,i]=mid(b); R[i,i]=rad(b); end; BallMatrix(C,R))
  svdlo(z) = (s = svdbox(G - Ball(z,0.0)*I)[end]; mid(s)-rad(s))
  svdlo(zs[1]); ref = [svdlo(z) for z in zs]; tsvd = @elapsed [svdlo(z) for z in zs]
  @printf("%s: k=%d  schur+defects %.3g s  svdbox per z %.3g s\n", name, k, tS, tsvd/16)
  ms = get(ENV, "MODE", "large") == "small" ? [1, 2, 4, 8, 16, 32, k ÷ 2] : [k - 8, k - 4, k - 2, k - 1]
  for m in unique(filter(m->1<=m<k, ms))
    f(z) = (RT = rump_oishi_2024_triangular_bound(sh(z), m); RG = CertifScripts.schur_to_original_resolvent_defects(RT, eF, eT; zmax=abs(z)); isfinite(RG) ? 1/RG : 0.0)
    f(zs[1]); v = [f(z) for z in zs]; t = @elapsed [f(z) for z in zs]
    bm = [argmax(m2 -> (RT=rump_oishi_2024_triangular_bound(sh(z), m2); isfinite(RT) ? 1/RT : 0.0), 1:k-1) for z in zs[1:4]]; @printf("   m=%3d  per z %.3g s   ratio min %.3g median %.3g   best m at 4 z: %s\n", m, t/16, minimum(v./ref), sort(v./ref)[8], bm)
  end
end
