# The payload of the Dataverse deposit of the numerics (a new version of doi:10.7910/DVN/HOZFS8):
# every file of the dataset directory of bench/datadir.jl, at its path in the dataset, with
# MANIFEST.sha256 and README.md at the root, written by CertifiedRecords.write_payload. Nothing is
# sent: the upload is `wdataverse deposit KrylovPseudospectra`, and it is Isaia's to start.
#
#   <PREFIX>/data/*             the records, their Manifests, the map grids, the table rows, as they are
#   <PREFIX>/frames/frames.<driver>.<operator>.<commit>.<host>.<i>.tar
#                               the frames of data/frames, one series per driver and operator, each
#                               archive at most CAP bytes (default 2e9); built with GNU tar in a fixed
#                               order with fixed owner and time, so that the same frames give the same
#                               archive; written to ARCHIVES (default <dataset>/archives) first
#   <PREFIX>/images/*, <PREFIX>/logs/*
#                               as they are
#   README.md                   with PREFIX unset: paper/dataverse_README.md, with the list of files and
#                               the header of every record appended
#
# COMMIT=<short commit>[,<short commit>...] keeps only the files of those commits of
# CertifiedPseudospectra: a file whose name carries one of them, or a log whose first line (written
# by wrun) names one of them; unset, everything in the dataset directory goes in. PAYLOAD is the
# payload directory, default ~/ResearchData/KrylovPseudospectra_Data/payload, where wdataverse
# looks for it. Files under it that the deposit does not hold are listed, not removed.
#
# PREFIX=<dir> puts the files under <dir>/ in the dataset, for a version that adds them beside the
# files already deposited (which are not in the payload, so that the export does not send them
# again). The README described above then goes to <dir>/README.md, and the README.md at the root is
# the published one with paper/dataverse_README_root.md appended: BASE_README=<file id>:<md5> names
# the published file, which is downloaded from DATAVERSE (default https://dataverse.harvard.edu) and
# checked against the MD5 that Dataverse gives for it. MANIFEST.sha256 at the root covers the files
# of the payload only.
#
# PACK=<stem>=<regex> puts the files of data/ whose names match <regex> into one archive
# data/<stem>.tar.gz in place of the files themselves (GNU tar in name order with fixed owner and
# time, gzip -n, so that the same files give the same archive; extracting it in data/ restores
# them), and says so in the README. Harvard Dataverse refused the six copies of the Manifest of
# bench/bz as loose files (HTTP 403 Forbidden on /add); the other Manifests went through.
#
#   wrun [COMMIT=...] [PREFIX=... BASE_README=...] paper/dataverse.jl
#                                                       (wrun --cmd 'julia +1.12 --project=paper')
using CertifiedRecords, Printf
include(joinpath(@__DIR__, "..", "bench", "datadir.jl"))

const SCRIPT = splitext(basename(@__FILE__))[1]
const COMMIT = get(ENV, "COMMIT", "")
const CAP = parse(Float64, get(ENV, "CAP", "2e9"))
const PAYLOAD = get(ENV, "PAYLOAD", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "payload"))
const ARCHIVES = get(ENV, "ARCHIVES", joinpath(DATAROOT, "archives"))
const PREFIX = strip(get(ENV, "PREFIX", ""), '/')
const BASE_README = get(ENV, "BASE_README", "")
const DATAVERSE = get(ENV, "DATAVERSE", "https://dataverse.harvard.edu")
isempty(PREFIX) || !isempty(BASE_README) || error("PREFIX=$PREFIX needs BASE_README=<file id>:<md5>")
println("# paper/$SCRIPT.jl on $HOST, CertifiedPseudospectra $(package_commit()), dataset $DATAROOT, " *
        "commit filter $(isempty(COMMIT) ? "none" : COMMIT), prefix $(isempty(PREFIX) ? "none" : PREFIX), " *
        "payload $PAYLOAD")

const COMMITS = filter(!isempty, split(COMMIT, ','))
# the first line of a log of wrun names the commit: "script ...  repo ...  commit <c>  pushed ..."
logcommit(path) = (m = match(r"\bcommit (\w+)\b", readline(path)); m === nothing ? "" : m.captures[1])
ofcommit(dir, f) = isempty(COMMITS) || any(c -> occursin(".$c.", f), COMMITS) ||
                   (dir == "logs" && logcommit(joinpath(LOGS, f)) in COMMITS)
plainfiles(dir, sub) = isdir(sub) ? sort(filter(f -> isfile(joinpath(sub, f)) && ofcommit(dir, f), readdir(sub))) : String[]
indataset(dir) = isempty(PREFIX) ? dir : "$PREFIX/$dir"

files = NamedTuple[]
for (dir, sub) in (("data", DATA), ("images", IMAGES), ("logs", LOGS))
    append!(files, [(; path = joinpath(sub, f), directory = indataset(dir)) for f in plainfiles(dir, sub)])
end

# PACK: the files of data/ that the server would not take as loose files, in one archive
const PACK = get(ENV, "PACK", "")
packed = String[]
if !isempty(PACK)
    stem, pat = split(PACK, '='; limit = 2)
    re = Regex(pat)
    packed = sort([basename(f.path) for f in files if f.directory == indataset("data") && occursin(re, basename(f.path))])
    isempty(packed) && error("PACK=$PACK matches no file of data/")
    filter!(f -> !(f.directory == indataset("data") && basename(f.path) in packed), files)
    mkpath(ARCHIVES)
    packpath = joinpath(ARCHIVES, "$stem.tar.gz")
    listfile = packpath * ".list"
    write(listfile, join(packed, "\n") * "\n")
    run(pipeline(`tar --create --file=- --directory=$DATA --dereference --sort=name
                  --mtime=2026-01-01T00:00:00Z --owner=0 --group=0 --numeric-owner --format=gnu
                  --files-from=$listfile`, `gzip -n -9`, packpath))
    rm(listfile)
    push!(files, (; path = packpath, directory = indataset("data")))
    println("data: $(length(packed)) files in $stem.tar.gz, $(filesize(packpath)) bytes")
end

# the frames: series <driver>.<operator> (the first two dotted parts of the name) and <commit>.<host>
mkpath(ARCHIVES)
series = Dict{String, Vector{String}}()
for f in filter(f -> endswith(f, ".jld2"), plainfiles("frames", FRAMES))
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
        push!(files, (; path = tarpath, directory = indataset("frames")))
        println("frames: $tarname, $(length(g)) files, $(filesize(tarpath)) bytes")
    end
end

# README: the committed text, the files, the header of every record
readme = joinpath(ARCHIVES, "README.$(package_commit()).$HOST.md")
open(readme, "w") do io
    write(io, read(joinpath(@__DIR__, "dataverse_README.md"), String))
    if !isempty(packed)
        println(io, "\nThe files ", join(("`$p`" for p in packed), ", "), " are in `data/$(first(split(PACK, '='))).tar.gz` " *
                    "and not beside it: Harvard Dataverse refused them as loose files (HTTP 403 Forbidden). " *
                    "`tar -xzf` in `data/` restores them byte for byte; their SHA-256 are listed below.")
    end
    println(io, "\n## Files\n")
    println(io, "| path | bytes |")
    println(io, "|---|---:|")
    for f in sort(files; by = f -> (f.directory, basename(f.path)))
        println(io, "| `$(f.directory)/$(basename(f.path))` | $(filesize(f.path)) |")
    end
    if !isempty(packed)
        println(io, "\nThe SHA-256 of the files in the archive:\n\n```")
        foreach(p -> println(io, file_sha256(joinpath(DATA, p)), "  ", p), packed)
        println(io, "```")
    end
    println(io, "\n## The header of every record\n")
    for f in filter(f -> f.directory == indataset("data") && endswith(f.path, ".tsv"), files)
        println(io, "`$(f.directory)/$(basename(f.path))`:\n\n```")
        foreach(l -> println(io, l), first(read_record(f.path)))
        println(io, "```\n")
    end
    println(io, "This README and MANIFEST.sha256 were written by paper/$SCRIPT.jl of CertifiedPseudospectra.jl " *
                "at $(package_commit()) on $HOST.")
end

# with PREFIX, this README describes <PREFIX>/, and the one at the root is the published one with
# paper/dataverse_README_root.md appended
if !isempty(PREFIX)
    push!(files, (; path = readme, directory = PREFIX, name = "README.md"))
    id, md5 = split(BASE_README, ':')
    base = joinpath(ARCHIVES, "README.published.$id.md")
    run(`curl --silent --show-error --fail --location --output $base $DATAVERSE/api/access/datafile/$id`)
    got = first(split(read(`md5sum $base`, String)))
    got == md5 || error("the published README (file $id) has MD5 $got, not $md5")
    readme = joinpath(ARCHIVES, "README.root.$(package_commit()).$HOST.md")
    write(readme, read(base, String) * "\n" * read(joinpath(@__DIR__, "dataverse_README_root.md"), String))
    println("README.md at the root: file $id of $DATAVERSE (MD5 $md5) and paper/dataverse_README_root.md")
end

res = write_payload(PAYLOAD, files; readme)
println("payload $PAYLOAD: $(length(res.sha)) files and README.md, MANIFEST.sha256")
isempty(res.extra) || println("under the payload but not in the deposit (not removed):\n  " * join(res.extra, "\n  "))
