#!/bin/bash
# The production run behind the numerics section of the paper and the Dataverse deposit: every
# driver of PIPELINE from one commit, on one machine, with the configurations of the paper (those
# of the run of October 2026). Each driver is started by wrun, which refuses an uncommitted script
# or tree and writes the log logs/<driver>.<config>.<commit>.<host>.log in the dataset directory;
# this script logs one line per start and end, with the exit status, to
# logs/production.<commit>.<host>.log.
#
#   ./production.sh
#
# The working tree must be clean: the records name the commit they were made from. The dataset
# directory is ~/ResearchData/KrylovPseudospectra_Data/numerics, or $PSOUT.
set -uo pipefail
cd "$(dirname "$0")"
[[ -z "$(git status --porcelain --untracked-files=no)" ]] || { echo "the working tree is not clean"; exit 1; }
COMMIT=$(git rev-parse --short HEAD)
HOST=$(hostname)
export PSOUT=${PSOUT:-$HOME/ResearchData/KrylovPseudospectra_Data/numerics}
LOGS=$PSOUT/logs
mkdir -p "$LOGS"
RUN=$LOGS/production.$COMMIT.$HOST.log
echo "# ./production.sh, CertifiedPseudospectra $COMMIT on $HOST, $(date +%Y-%m-%dT%H:%M:%S%:z)" >> "$RUN"
stamp() { date +%Y-%m-%dT%H:%M:%S%:z; }
JB='julia +1.12 --project=bench --startup-file=no'
JZ='julia +1.12 --project=bench/bz --startup-file=no'
# run <config> <julia command> [KEY=VALUE ...] <driver> [args ...]
# wrun takes a tag of [A-Za-z0-9._], so the commas of a configuration become _ in the log's name;
# this log keeps the configuration as given.
run() {
  local cfg=$1 cmd=$2; shift 2
  echo "$(stamp) start $cfg" >> "$RUN"
  wrun --out "$PSOUT" --tag "${cfg//,/_}.$COMMIT" --cmd "$cmd" PSOUT="$PSOUT" "$@" > /dev/null 2>&1
  local status=$?   # before $(stamp), whose subshell would reset $? to 0
  echo "$(stamp) end   $cfg status $status" >> "$RUN"
  return $status
}
R1="JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2"

for p in bench bench/bz paper; do
  julia +1.12 --project=$p --startup-file=no -e 'using Pkg; Pkg.instantiate()' || exit 1
done
run matrices "$JB" bench/fetch_matrices.jl || exit 1

# experiments 1 and 2, Table 3b (floating point)
( run all "$JB" OPENBLAS_NUM_THREADS=8 bench/reach_diagnostic.jl
  run all "$JB" bench/frame_exact_sv.jl ) &
for g in airy200,orrsom200,convdiff_cheb200,rdb200 davies200,grcar500,kahan500,landau400,nos3,olm1000,rdb800l hatano2000 qh1484,rdb2048; do
  run "$g" "$JB" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=4 bench/ideal_sides.jl "$g" &
done

# experiments 3 and 4 on the unsampled operators, then the maps of experiment 4
ef() { run "$1.$2" "$JB" $R1 bench/effective_frame.jl "$1" "$2"; }
cf() { run "$1.qr" "$JB" $R1 bench/certify_feasible.jl "$1" qr; }
( ef airy200,orrsom200,convdiff_cheb200,rdb200 qr; cf airy200,orrsom200,convdiff_cheb200,rdb200 ) &
( ef kahan500,landau400,grcar500 qr; cf kahan500 ) &
( ef nos3 qr; cf nos3 ) &
( ef kahan500,rdb200 qlp ) &
( ef kahan500,rdb200 svd ) &
# qh1484 is in Tables 1 to 3 only; its certify_feasible run (stopped at 92 hours) is not in Table 4
ef qh1484 qr &
( ef olm1000,rdb800l qr; cf rdb800l
  run rdb800l.N8 "$JB" N=8 JULIA_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 bench/paper_maps.jl rdb800l ) &
( ef davies200 qr; cf davies200
  run davies200.N30 "$JB" N=30 ZOOMR=2 NGZ=300 JULIA_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 bench/paper_maps.jl davies200 ) &

# experiments 3 and 4 on the sampled operators
# rdb5000 is not rerun: Table 4 keeps its run of October 2026 (34 radii, all shards ended)
for spec in hatano2000:2 rdb2048:2; do
  op=${spec%%:*}; S=${spec##*:}
  ( for i in $(seq 0 $((S-1))); do
      run "$op.qr.sampled.s${i}of$S" "$JB" NSAMPLE=48 SHARD=$i/$S $R1 bench/effective_frame.jl "$op" qr &
    done; wait
    for i in $(seq 0 $((S-1))); do
      run "$op.qr.sampled.s${i}of$S" "$JB" NSAMPLE=48 SHARD=$i/$S $R1 bench/certify_feasible.jl "$op" qr &
    done; wait ) &
done

# experiment 5 and its maps
( for KE in 12 16; do
    ( run "k$KE.xi0.1" "$JZ" JULIA_NUM_THREADS=8 OPENBLAS_NUM_THREADS=2 bench/bz/exp5_bz.jl $KE 0.1
      run "k$KE.xi0.1.N4" "julia +1.12 -t 12 --project=bench/bz --startup-file=no" OPENBLAS_NUM_THREADS=2 \
        bench/bz/paper_map_bz.jl 0.1 $KE 4 900 15 ) &
  done; wait
  run map_bz_exp5 "$JB" bench/draw_bz_map.jl map_bz_exp5 k12.xi0.1.N4 k16.xi0.1.N4 ) &
wait

# the example of Section sec:frame
run all "$JB" OPENBLAS_NUM_THREADS=8 bench/frame_example.jl

# the measurements that read the frames above
run all "$JB" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=8 bench/moment_bound.jl
run raw "$JB" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bench/sigma11_bounds.jl raw
run frames "$JB" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bench/sigma11_bounds.jl frames
echo "$(stamp) production complete" >> "$RUN"
