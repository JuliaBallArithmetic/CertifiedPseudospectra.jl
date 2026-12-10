# check_circle with the samples on Distributed workers (distributed_sigma11): the same certificate
# as on the threads, on a BigFloat pencil, for a circle that passes and one that fails.
using Distributed

@testset "distributed_sigma11" begin
    pids = addprocs(2; exeflags = "--project=$(Base.active_project())")
    try
        @everywhere pids using CertifiedPseudospectra, BallArithmetic, LinearAlgebra
        setprecision(BigFloat, 256) do
            n = 40
            A = diagm(0 => big(0.5) .^ (0:(n - 1)), 1 => fill(big(0.1), n - 1))
            Ab = BallMatrix(A)
            R = 0.375
            A64 = Float64.(A)
            Q, _ = two_sided_frame(x -> A64 * x, x -> A64' * x, n, R; ks = 10)
            Qb = BallMatrix(Matrix{BigFloat}(Q))
            Pb = BallMatrix(Matrix{BigFloat}(I, n, n)) - Qb * Qb'
            sc = certify_split(LinOp(Ab), Q;
                far_bound = (svd_bound_L2_opnorm(Pb * Ab * Pb), svd_bound_L2_opnorm(Ab)))
            ev = distributed_sigma11(WorkerPool(pids), sc)
            for (c, r) in ((0.0, R), (big(0.5) + 0im, big(1e-6)), (0.0, 0.5))
                t = check_circle(sc, c, r; region = c == 0 ? :exterior : :interior)
                d = check_circle(sc, c, r; region = c == 0 ? :exterior : :interior, evaluate = ev)
                @test (d.ok, d.floor, d.nevals, d.minσ11, d.minσ22, d.reason) ==
                      (t.ok, t.floor, t.nevals, t.minσ11, t.minσ22, t.reason)
            end
            # counts go through the same keyword
            @test count_exterior(sc, R; evaluate = ev)[1:2] == count_exterior(sc, R)[1:2]
        end
    finally
        rmprocs(pids)
    end
end
