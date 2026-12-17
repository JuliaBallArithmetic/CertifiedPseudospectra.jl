# The payload of the Dataverse deposit of the numerics (a new version of doi:10.7910/DVN/HOZFS8):
# every file of the dataset directory of bench/datadir.jl, at its path in the dataset, with
# MANIFEST.sha256 and README.md at the root, written by CertifiedRecords.write_payload. Nothing is
# sent: the upload is `wdataverse deposit KrylovPseudospectra`, and it is Isaia's to start.
#
#   data/*                      the records, their Manifests, the map grids, the table rows, as they are
#   frames/frames.<driver>.<operator>.<commit>.<host>.<i>.tar
#                               the frames of data/frames, one series per driver and operator, each
#                               archive at most CAP bytes (default 2e9); built with GNU tar in a fixed
#                               order with fixed owner and time, so that the same frames give the same
#                               archive; written to ARCHIVES (default <dataset>/archives) first
#   images/*, logs/*            as they are
#   README.md                   paper/dataverse_README.md, with the list of files and the header of
#                               every record appended
#
# COMMIT=<short commit> keeps only the files of that commit of CertifiedPseudospectra (the name of
# every file carries it); unset, everything in the dataset directory goes in. PAYLOAD is the
# payload directory, default ~/ResearchData/KrylovPseudospectra_Data/payload, where wdataverse
# looks for it. Files under it that the deposit does not hold are listed, not removed.
#
#   wrun [COMMIT=...] paper/dataverse.jl                (wrun --cmd 'julia +1.12 --project=paper')
using CertifiedRecords, Printf
include(joinpath(@__DIR__, "..", "bench", "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const COMMIT = get(ENV, "COMMIT", "")
const CAP = parse(Float64, get(ENV, "CAP", "2e9"))
const PAYLOAD = get(ENV, "PAYLOAD", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "payload"))
const ARCHIVES = get(ENV, "ARCHIVES", joinpath(DATAROOT, "archives"))
println("# paper/$SCRIPT.jl on $HOST, CertifiedPseudospectra $(package_commit()), dataset $DATAROOT, " *
        "commit filter $(isempty(COMMIT) ? "none" : COMMIT), payload $PAYLOAD")

ofcommit(f) = isempty(COMMIT) || occursin(".$COMMIT.", f)
plainfiles(dir) = isdir(dir) ? sort(filter(f -> isfile(joinpath(dir, f)) && ofcommit(f), readdir(dir))) : String[]

files = NamedTuple[]
for (dir, sub) in (("data", DATA), ("images", IMAGES), ("logs", LOGS))
    append!(files, [(; path = joinpath(sub, f), directory = dir) for f in plainfiles(sub)])
end

# the frames: series <driver>.<operator> (the first two dotted parts of the name) and <commit>.<host>
mkpath(ARCHIVES)
series = Dict{String, Vector{String}}()
for f in filter(f -> endswith(f, ".jld2"), plainfiles(FRAMES))
    p = split(f, '.')
    push!(get!(series, "$(p[1]).$(p[2]).$(p[end-2]).$(p[end-1])", String[]), f)
end
for (key, fs) in sort(collect(series))
    groups, cur, size_ = Vector{String}[], String[], 0.0
    for f in sort(fs)
        s = filesize(joinpath(FRAMES, f))
        if !isempty(cur) && size_ + s > CAP
            push!(groups, cur); cur, size_ = String[], 0.0
        end
        push!(cur, f); size_ += s
    end
    isempty(cur) || push!(groups, cur)
    for (i, g) in enumerate(groups)
        d, op, c, h = split(key, '.')
        tarname = "frames.$d.$op.$c.$h.$i.tar"
        tarpath = joinpath(ARCHIVES, tarname)
        listfile = tarpath * ".list"
        write(listfile, join(g, "\n") * "\n")
        run(`tar --create --file=$tarpath --directory=$FRAMES --dereference --sort=name
             --mtime=2026-01-01T00:00:00Z --owner=0 --group=0 --numeric-owner --format=gnu
             --files-from=$listfile`)
        rm(listfile)
        push!(files, (; path = tarpath, directory = "frames"))
        println("frames: $tarname, $(length(g)) files, $(filesize(tarpath)) bytes")
    end
end

# README: the committed text, the files, the header of every record
readme = joinpath(ARCHIVES, "README.$(package_commit()).$HOST.md")
open(readme, "w") do io
    write(io, read(joinpath(@__DIR__, "dataverse_README.md"), String))
    println(io, "\n## Files\n")
    println(io, "| path | bytes |")
    println(io, "|---|---:|")
    for f in sort(files; by = f -> (f.directory, basename(f.path)))
        println(io, "| `$(f.directory)/$(basename(f.path))` | $(filesize(f.path)) |")
    end
    println(io, "\n## The header of every record\n")
    for f in filter(f -> f.directory == "data" && endswith(f.path, ".tsv"), files)
        println(io, "`data/$(basename(f.path))`:\n\n```")
        foreach(l -> println(io, l), first(read_record(f.path)))
        println(io, "```\n")
    end
    println(io, "This README and MANIFEST.sha256 were written by paper/$SCRIPT.jl of CertifiedPseudospectra.jl " *
                "at $(package_commit()) on $HOST.")
end

res = write_payload(PAYLOAD, files; readme)
println("payload $PAYLOAD: $(length(res.sha)) files and README.md, MANIFEST.sha256")
isempty(res.extra) || println("under the payload but not in the deposit (not removed):\n  " * join(res.extra, "\n  "))
