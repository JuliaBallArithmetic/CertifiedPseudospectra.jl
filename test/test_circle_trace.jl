# check_circle(...; trace): the record holds every point evaluated and every arc tested, the
# accepted arcs cover the circle, and their least floor and minima are those of the CircleCheck.
@testset "CircleTrace" begin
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
        for (c, r) in ((0.0, R), (big(0.5) + 0im, big(1e-6)), (big(0.25) + 0im, big(1e-3)))
            region = c == 0 ? :exterior : :interior
            t = CircleTrace()
            chk = check_circle(sc, c, r; region, trace = t)
            plain = check_circle(sc, c, r; region)
            @test (chk.ok, chk.floor, chk.nevals, chk.minσ11, chk.minσ22, chk.reason) ==
                  (plain.ok, plain.floor, plain.nevals, plain.minσ11, plain.minσ22, plain.reason)
            @test chk.ok
            @test t.center == chk.center && t.radius == chk.radius
            @test length(t.samples) == chk.nevals
            @test allunique(first.(t.samples))
            acc = filter(a -> a[7], t.arcs)
            @test minimum(a[6] for a in acc) == chk.floor
            @test minimum(a[4] for a in acc) == chk.minσ11
            @test minimum(a[5] for a in acc) == chk.minσ22
            # the accepted arcs cover [0, 2π] with no gap
            iv = sort([(a[1], a[2]) for a in acc])
            @test iv[1][1] == 0.0 && iv[end][2] == 2π
            @test all(iv[i][2] == iv[i + 1][1] for i in 1:(length(iv) - 1))
            # every sample's σ11 is the evaluator's lower bound at that point
            θ, s11, _ = t.samples[1]
            z = t.center + t.radius * cis(oftype(real(t.center), θ))
            @test s11 == Float64(sigma11_lo(sc, z), RoundDown)
        end
    end
end
