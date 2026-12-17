# Invariants a published dataset depends on. Each corresponds to a real failure
# that cost real time; all are cheap enough to run on every commit.
using Test

const ROOT = dirname(@__DIR__)

"Dependencies pinned to a local working copy, which no clone can reconstruct."
function dev_path_deps(manifest::AbstractString)
    offenders, current = String[], ""
    for line in eachline(manifest)
        m = match(r"^\[\[deps\.(.+)\]\]$", strip(line))
        m !== nothing && (current = m.captures[1])
        pm = match(r"^\s*path\s*=\s*\"(.*)\"\s*$", line)
        # path = "." is the project's own entry, which Julia always records.
        # Only a path pointing somewhere ELSE is a dev dependency.
        if pm !== nothing && pm.captures[1] != "."
            push!(offenders, "$current => $(pm.captures[1])")
        end
    end
    return offenders
end

"The environments the experiments, the tables, the figures and the deposit run in."
const ENVIRONMENTS = ("bench", joinpath("bench", "bz"), joinpath("bench", "fpsweep"), "paper")

"The `[sources]` entries of a Project.toml that name neither a GitHub URL with a full commit nor this repository."
function unpinned_sources(project::AbstractString, dir::AbstractString)
    bad, insources = String[], false
    for line in eachline(project)
        t = strip(line)
        startswith(t, "[") && (insources = t == "[sources]"; continue)
        (insources && !isempty(t) && !startswith(t, "#")) || continue
        name = strip(split(t, "=")[1])
        pm = match(r"path\s*=\s*\"([^\"]*)\"", t)
        if pm !== nothing
            normpath(joinpath(ROOT, dir, pm.captures[1])) == normpath(ROOT * "/") || push!(bad, name)
        elseif match(r"url\s*=\s*\"https://github\.com/[^\"]+\"", t) === nothing ||
               match(r"rev\s*=\s*\"[0-9a-f]{40}\"", t) === nothing
            push!(bad, name)
        end
    end
    return bad
end

@testset "reproducibility" begin

    # A `path = "../Foo.jl"` entry pins a dependency to a working copy nobody
    # else has, so the environment behind a published result cannot be rebuilt
    # from the repository -- and it silently stops matching the version it
    # claims as soon as that directory moves on.
    @testset "Manifest pins no dev paths" begin
        manifest = joinpath(ROOT, "Manifest.toml")
        @test isfile(manifest)
        if isfile(manifest)
            offenders = dev_path_deps(manifest)
            isempty(offenders) || @info "dev-path dependencies" offenders
            @test isempty(offenders)
        end
    end

    # The bench environments run the paper's experiments, so they obey the same rule;
    # a path inside this repository (the package itself, `..` or `../..`) is the
    # one a clone reconstructs, and any other is a working copy elsewhere.
    @testset "bench Manifests pin no paths outside the repository" begin
        for dir in ENVIRONMENTS
            manifest = joinpath(ROOT, dir, "Manifest.toml")
            @test isfile(manifest)
            isfile(manifest) || continue
            outside = filter(dev_path_deps(manifest)) do o
                p = strip(split(o, " => ")[2])
                isabspath(p) || normpath(joinpath(ROOT, dir, p)) != normpath(ROOT * "/")
            end
            isempty(outside) || @info "path dependencies outside the repository" dir outside
            @test isempty(outside)
        end
    end

    # Data does not live in the code repository. A committed binary lets the
    # code quietly stop being able to regenerate it.
    @testset "no data committed under data/" begin
        tracked = try
            split(readchomp(`git -C $ROOT ls-files data/`), '\n'; keepempty=false)
        catch
            String[]
        end
        bad = filter(f -> any(endswith(f, e) for e in
                     (".jls", ".jld2", ".h5", ".hdf5", ".arrow", ".npy", ".mat")), tracked)
        isempty(bad) || @info "data committed to the code repo" bad
        @test isempty(bad)
    end

    # A source by branch name, by a short hash or by a path elsewhere moves under the
    # experiments; only a full commit on GitHub, or this repository, names one tree.
    @testset "[sources] by GitHub URL and full commit" begin
        for dir in ENVIRONMENTS
            project = joinpath(ROOT, dir, "Project.toml")
            @test isfile(project)
            isfile(project) || continue
            bad = unpinned_sources(project, dir)
            isempty(bad) || @info "sources not pinned to a commit on GitHub" dir bad
            @test isempty(bad)
        end
    end

    # The experiments write into the dataset directory, never into ~/scratch or a
    # session scratchpad: a run there leaves no provenance once the directory goes.
    @testset "no driver writes under scratch" begin
        drivers = split(readchomp(`git -C $ROOT ls-files bench paper`), '\n'; keepempty=false)
        bad = filter(drivers) do f
            endswith(f, ".jl") || endswith(f, ".sh") || return false
            any(eachline(joinpath(ROOT, f))) do line
                code = split(line, '#')[1]
                occursin(r"\"scratch\"|/scratch/|~/scratch", code)
            end
        end
        isempty(bad) || @info "drivers with a scratch path" bad
        @test isempty(bad)
    end
end
