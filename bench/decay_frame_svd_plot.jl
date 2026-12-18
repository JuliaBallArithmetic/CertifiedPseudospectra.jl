using Plots, DelimitedFiles, LaTeXStrings
gr()

datadir = joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "pseudospectra")
outdir = joinpath(homedir(), "Write", "KrylovPseudospectra", "figures")
data, header = readdlm(joinpath(datadir, "decay_frame_svd.nighthawk.csv"), ','; header=true)
header = vec(header)
col = Dict(h=>i for (i,h) in enumerate(header))

names_order = ["rdb200","rdb800l","rdb2048","nos3","olm1000","qh1484","grcar500","kahan500",
               "davies200","airy200","orrsom200","landau400","hatano2000","convdiff_cheb200"]

decfmt(x) = x == round(x) ? string(Int(round(x))) : string(round(x, sigdigits=2))

p1 = plot(xlabel="frame size "*L"k", ylabel=L"\bar g / \bar a", yscale=:log10, xscale=:log10,
          xformatter=decfmt, legend=:outertopright, size=(1100,500),
          bottom_margin=6Plots.mm, left_margin=6Plots.mm, right_margin=2Plots.mm, top_margin=3Plots.mm)
hline!(p1, [1.0], color=:black, label="")
p2 = plot(xlabel="frame size "*L"k", ylabel=L"\gamma_1\gamma_2 / (R(R-\bar g))", yscale=:log10, xscale=:log10,
          xformatter=decfmt, legend=false,
          bottom_margin=6Plots.mm, left_margin=8Plots.mm, right_margin=2Plots.mm, top_margin=3Plots.mm)
hline!(p2, [1.0], color=:black, label="")

palette_colors = palette(:auto, length(names_order))

for (ci, name) in enumerate(names_order)
    rows = findall(==(name), data[:,col["operator"]])
    isempty(rows) && continue
    ks = Int.(data[rows, col["k"]])
    gbar = Float64.(data[rows, col["gbar"]])
    g1 = Float64.(data[rows, col["g1"]])
    g2 = Float64.(data[rows, col["g2"]])
    abar = Float64.(data[rows, col["abar"]])
    R = Float64.(data[rows, col["R"]])
    c = palette_colors[ci]

    y1 = gbar ./ abar
    y1plot = [v > 0 ? v : NaN for v in y1]
    plot!(p1, ks, y1plot, label=name, color=c)

    ratio = fill(NaN, length(ks))
    active = falses(length(ks))
    for i in eachindex(ks)
        if !isnan(gbar[i]) && gbar[i] < R[i]
            rr = g1[i]*g2[i] / (R[i]*(R[i]-gbar[i]))
            if rr > 0
                ratio[i] = rr
                active[i] = true
            end
        end
    end
    plot!(p2, ks, ratio, label=name, color=c)
    firstk = findfirst(active)
    if firstk !== nothing
        scatter!(p2, [ks[firstk]], [ratio[firstk]], color=c, markersize=8, markerstrokecolor=:black, label="")
    end
end

plt = plot(p1, p2, layout=(1,2), size=(1500,600))
savefig(plt, joinpath(outdir, "decay_frame.pdf"))
println("replotted certified")
