# The matrices of Matrix Market and of the SuiteSparse collection that the operators of
# pseudospectra_ops.jl read, downloaded into MATDIR (datadir.jl;
# ~/ResearchData/KrylovPseudospectra_Data/matrices) and checked against the SHA-256 below, of the
# file as served and of the .mtx it holds. A matrix already in MATDIR with the right SHA-256 is
# not downloaded again; any mismatch is an error, and nothing that failed the check is kept under
# the name the operators read.
#
# The SHA-256 were taken on 2026-12-17 from the files the experiments of 2026-10 read
# (fpsweep/matrices of the dataset) and compared, the same day, with the files the two servers
# returned: equal for all seven.
#
#   julia +1.12 --project=bench bench/fetch_matrices.jl
using Downloads
include(joinpath(@__DIR__, "datadir.jl"))

const NIST = "https://math.nist.gov/pub/MatrixMarket2"
const SSMC = "https://sparse.tamu.edu/MM"

# name => (url, SHA-256 of the download, SHA-256 of the .mtx)
const MATRICES = [
    "rdb200" => ("$NIST/NEP/brussel/rdb200.mtx.gz",
        "44d37ed9621cf31444062f75937f5a838b8f06022084a26bb32338247572962c",
        "55ba8fcb94001815d4eb6444e4cee4398b974418b79a2b4c45f65ee194e8b0b5"),
    "rdb800l" => ("$NIST/NEP/brussel/rdb800l.mtx.gz",
        "24bf1e953150c31535b683c2503c75564d1bd1589d1f906f28842d9d0bceed1e",
        "152dabab7091f096bdbe8fac1bcf9be58bbe34583f48c0d399687aae7f8ea795"),
    "rdb2048" => ("$NIST/NEP/brussel/rdb2048.mtx.gz",
        "8183814d25295695aca4bbe57d6547217e1717c22fe62ff98b82bc6cd566dce0",
        "16e0736d668e09c256ce8588a15af0eddb6e52bc1c173cd3715bace21063fa9d"),
    "rdb5000" => ("$SSMC/Bai/rdb5000.tar.gz",
        "8c47ebca27ff6c9501a171d5cef04dbdfdc30f65856483775c0476077a6ef01d",
        "1a0f6d295d6b560c9020da52f47902ac69b9d273c3ea15078a29934d3a78ab64"),
    "qh1484" => ("$NIST/NEP/quebec/qh1484.mtx.gz",
        "2cae11f5d0363de468ca678f6619b2fdcc1d553dae82e5a768c5cd4154041c09",
        "1e4054eb9d9b6f19c38521337cc1ea8521fb40e32d8384994ee0790d03a7570b"),
    "olm1000" => ("$NIST/NEP/olmstead/olm1000.mtx.gz",
        "97ee85b17fa3aae473d1ca2f7cb49bfee444837485127fc1c747ef8831df8bec",
        "852b050aefe7903537184c85974d2a61f6ed85b676b25d82bbf8ef2b2a6e09a5"),
    "nos3" => ("$NIST/Harwell-Boeing/lanpro/nos3.mtx.gz",
        "83337fac6e0785af7043ba216cb54795b98bcab4903375f14ef23d2fc05e1def",
        "8b600cd3486f823a2a82aaf552792701d74e89d5eda55c1af199645d29dc17e5"),
]

function check(path, sha)
    got = file_sha256(path)
    got == sha || error("$path: SHA-256 $got, expected $sha")
end

function fetch_matrix(name, url, sha_dl, sha_mtx)
    mtx = joinpath(MATDIR, "$name.mtx")
    if isfile(mtx) && file_sha256(mtx) == sha_mtx
        println("$name: on record, $mtx")
        return
    end
    mktempdir(MATDIR) do tmp
        dl = joinpath(tmp, basename(url))
        Downloads.download(url, dl)
        check(dl, sha_dl)
        out = joinpath(tmp, "$name.mtx")
        if endswith(url, ".tar.gz")
            run(`tar -xzf $dl -C $tmp`)
            mv(joinpath(tmp, name, "$name.mtx"), out)
        else
            run(pipeline(`gunzip -c $dl`; stdout = out))
        end
        check(out, sha_mtx)
        mv(out, mtx; force = true)
    end
    println("$name: downloaded from $url, SHA-256 checked, $mtx")
end

mkpath(MATDIR)
println("# bench/fetch_matrices.jl on $HOST, CertifiedPseudospectra $(package_commit()), into $MATDIR")
for (name, (url, sha_dl, sha_mtx)) in MATRICES
    fetch_matrix(name, url, sha_dl, sha_mtx)
end
