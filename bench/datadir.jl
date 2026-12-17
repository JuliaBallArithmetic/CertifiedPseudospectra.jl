# Where the experiments of the numerics section write and read, and how a record is started.
#
# The dataset directory is ~/ResearchData/KrylovPseudospectra_Data/numerics, or the directory in
# the environment variable PSOUT, with the layout of the estate:
#
#   data/                 the records (CertifiedRecords, tab-separated) and data/frames/, the
#                         frames each certificate was formed on (save_certificate.jl, JLD2)
#   images/               the figures, named after the script, the commit and the host
#   logs/                 the logs wrun writes, one per run
#   README.md
#
# A record is data/<script>.<configuration>.<commit>.<host>.tsv: its header (run_header) names
# the script, the host, the time, the commit of CertifiedPseudospectra and whether its tree was
# clean, the Julia version, the Julia and BLAS threads and the parameters; every row carries the
# wall-clock seconds from the start of the run (`seconds`) and the copy of the Manifest of the run
# (`environment`, save_environment). A record of the same commit and host that already exists is
# continued: a row whose key is on record is not computed again.
#
# The matrices of Matrix Market and SuiteSparse are read from MATDIR,
# ~/ResearchData/KrylovPseudospectra_Data/matrices, where bench/fetch_matrices.jl puts them.
using CertifiedPseudospectra, CertifiedRecords, LinearAlgebra

const DATAROOT = get(ENV, "PSOUT", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "numerics"))
const DATA = joinpath(DATAROOT, "data")
const FRAMES = joinpath(DATA, "frames")
const IMAGES = joinpath(DATAROOT, "images")
const LOGS = joinpath(DATAROOT, "logs")
const MATDIR = get(ENV, "MATDIR", joinpath(homedir(), "ResearchData", "KrylovPseudospectra_Data", "matrices"))
const HOST = gethostname()

"The short commit of this package, as run_header writes it, or `unknown`."
package_commit() =
    try readchomp(`git -C $(pkgdir(CertifiedPseudospectra)) rev-parse --short HEAD`) catch; "unknown" end

"`data/<script>.<config>.<commit>.<host>.tsv`, the record a run of `script` at this commit writes."
record_path(script::AbstractString, config::AbstractString) =
    joinpath(DATA, "$script.$config.$(package_commit()).$HOST.tsv")

"""
    start_record(script, config, columns; path = "bench/<script>.jl", params...)
        -> (; file, environment, t0, created)

Open the record of `script` for `config` (`record_path`), with the header of run_header, which
names the driver by `path`, and the `columns` followed by `seconds` and `environment`, unless it
exists already, in which case it is continued; copy the Manifest of the run beside it. `t0` is the
start of the run, for `seconds`.
"""
function start_record(script::AbstractString, config::AbstractString, columns;
                      path::AbstractString = "bench/$script.jl", params...)
    file = record_path(script, config)
    created = open_record(file, run_header(CertifiedPseudospectra, path; params...),
                          vcat(collect(columns), ["seconds", "environment"]))
    return (; file, environment = save_environment(file), t0 = time(), created)
end

"Append `row`, then the seconds since the start of the run and the environment of `rec`."
append_row(rec, row) = append_record(rec.file, vcat(collect(row), [round(time() - rec.t0; digits = 1), rec.environment]))

"""
    one_blas_thread(f) -> f()

`f()` with BLAS on one thread, the number of threads restored afterwards. The drivers take their
radii (R = sqrt(|λ_N||λ_{N+1}|), and with them the gaps N) and the dense singular values from the
dense eigenvalues and SVD of A, and LAPACK returns different doubles at different numbers of BLAS
threads: on nighthawk, at 1, 2, 4 and 64 threads, only kahan500, hatano2000 and rdb200 of the
fourteen operators tried gave the same eigenvalues at every number of threads by both eigvals and
eigen, and davies200, airy200, grcar500 and qh1484 gave different numbers of gaps, while two runs at
the same number of threads agreed bit for bit (bench/radii_determinism.jl, 2026-12-17). With one thread the radii no longer depend on the
OPENBLAS_NUM_THREADS of the run; they still depend on the build of OpenBLAS and the machine.
"""
function one_blas_thread(f)
    nt = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        return f()
    finally
        BLAS.set_num_threads(nt)
    end
end

"""
    input_record(script, config) -> (; file, header, rows)

The record of another driver that this one reads: the latest of `script.config` for this host
(`latest_record`), whatever its commit; a driver names the file in its own header.
"""
function input_record(script::AbstractString, config::AbstractString)
    file = latest_record(DATA, "$script.$config")
    header, rows = read_record(file)
    return (; file, header, rows)
end

"""
    input_records(script, config_prefix) -> Vector of (; file, header, rows)

The latest record (`latest_record`) of every configuration of `script` on this host whose name is
`config_prefix` or starts with `config_prefix.`, in the order of the configurations' names: for a
driver that reads every shard and tag of another one.
"""
function input_records(script::AbstractString, config_prefix::AbstractString)
    pre = "$script.$config_prefix"
    configs = Set{String}()
    for f in readdir(DATA)
        (startswith(f, pre * ".") && endswith(f, ".$HOST.tsv")) || continue
        parts = split(f[ncodeunits(script) + 2:end - ncodeunits(".$HOST.tsv")], '.')
        length(parts) >= 2 || continue
        cfg = join(parts[1:end-1], '.')            # the last part is the commit
        (cfg == config_prefix || startswith(cfg, config_prefix * ".")) && push!(configs, cfg)
    end
    return [input_record(script, c) for c in sort!(collect(configs))]
end
