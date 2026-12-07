# sec:depth: the search for k_s, first on outcomes given in advance (the order of the trials), then
# on a matrix, where each trial is a frame, a far block bound and a cover.

@testset "depth_search: the order of the trials" begin
    # ḡ < R from ks = 5, the cover from ks = 11
    trial = ks -> (; g_ok = ks >= 5, cover_ok = ks >= 11)
    ks, r, h = depth_search(trial; k0 = 3, kmax = 100)
    @test ks == 11 && r.cover_ok
    # 0 and k0 = 3 fail, 6 passes, bisection 4, 5; then from 5 doubling 10, 20, bisection 15, 12, 11
    @test first.(h) == [0, 3, 6, 4, 5, 10, 20, 15, 12, 11]
    # a frame that passes at once is kept
    ks, _, h = depth_search(_ -> (; g_ok = true, cover_ok = true); k0 = 7, kmax = 10)
    @test ks == 0 && first.(h) == [0]
    # past the cap: declared, not returned
    ks, r, h = depth_search(ks -> (; g_ok = ks >= 50, cover_ok = true); k0 = 3, kmax = 20)
    @test ks == -1 && r === nothing && first.(h) == [0, 3, 6, 12, 20]
    # k0 = 0 is taken as 1
    _, _, h = depth_search(ks -> (; g_ok = ks >= 1, cover_ok = true); k0 = 0, kmax = 10)
    @test first.(h) == [0, 1]
end

@testset "depth_search: a matrix" begin
    n = 160
    A = decaying(n; ρ = 0.6, seed = 42, nbig = 3)             # runtests.jl
    ma = sort(abs.(eigvals(A)); rev = true)
    R = (ma[3] + ma[4]) / 2
    _, _, σ = gkl(x -> A * x, x -> A' * x, n, n)
    k0 = count(>=(R), σ)
    function trial(ks; keig = true)
        Q, _ = two_sided_frame(x -> A * x, x -> A' * x, n, R; ks, keig)
        sc = certify_split(A, Q; target = R)
        sc.gbar < R || return (; g_ok = false, cover_ok = false, count = -1)
        cnt, ok, _ = count_exterior(sc, R; nθ = 64, maxdepth = 64)
        return (; g_ok = true, cover_ok = ok, count = cnt)
    end
    ks, r, h = depth_search(trial; k0, kmax = n ÷ 4)
    @test ks >= 0 && r.g_ok && r.cover_ok && r.count == 3
    # the search went from failing to passing at ks: ks - 1 was tried and failed, unless ks = 0
    tried = Dict(h)
    @test ks == 0 || (haskey(tried, ks - 1) && !(tried[ks - 1].g_ok && tried[ks - 1].cover_ok))
    @printf("  depth_search: k0 = %d, ks = %d, trials %s\n", k0, ks, string(first.(h)))
    # without the eigendirections ks = 0 is the empty frame and fails, so the search climbs
    ks, r, h = depth_search(k -> trial(k; keig = false); k0, kmax = n ÷ 4)
    @test ks > 0 && r.cover_ok && r.count == 3 && first(h)[1] == 0 && h[2][1] == k0
    tried = Dict(h)
    @test !(tried[ks - 1].g_ok && tried[ks - 1].cover_ok)
    @printf("  depth_search without eigendirections: ks = %d, trials %s\n", ks, string(first.(h)))
end
