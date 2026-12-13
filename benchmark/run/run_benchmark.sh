#!/usr/bin/env bash
# Runs the WGCNA / iWGCNA / PyWGCNA benchmark in the Docker images.
#
#   tool label        software                         image                              script
#   wgcna_refblas     R WGCNA, reference BLAS/LAPACK   dockerpjhuang/iwgcna:refblas       scripts/wgcna_benchmark.R
#   iwgcna_openblas   R WGCNA, OpenBLAS 0.3.31         dockerpjhuang/iwgcna:openblas_py   scripts/wgcna_benchmark.R
#   pywgcna           PyWGCNA 2.2.1, OpenBLAS 0.3.31   dockerpjhuang/iwgcna:openblas_py   scripts/pywgcna_benchmark.py
#
# Usage:
#   bash run/run_benchmark.sh all                 # the three tools, one after another
#   bash run/run_benchmark.sh wgcna_refblas       # one tool (also iwgcna_openblas, pywgcna)
#
# Settings (environment variables, defaults in brackets):
#   THREADS      threads for WGCNA, BLAS and numpy                   [32]
#   CPUSET       CPUs the container may use (docker --cpuset-cpus)   [0-(THREADS-1)]
#   GENES        gene-set sizes                                      [2000 5000 8000 10000 15000 20000 25000 30000]
#   REPLICATES   replicate numbers                                   [1 2 3]
#   RESULTS_DIR  output folder, relative to the repository root      [results]
#   IMAGE_REFBLAS / IMAGE_OPENBLAS   image names, e.g. pinned by digest
#                [dockerpjhuang/iwgcna:refblas / dockerpjhuang/iwgcna:openblas_py]
#
# Runs are serial (never run two launchers at the same time). Runs already recorded with exit
# status 0 in <RESULTS_DIR>/<tool>/memory.csv are skipped, so an interrupted launcher can be
# restarted. Outputs per tool, in <RESULTS_DIR>/<tool>/:
#   timings.csv       one row per run: stage timings, selected power, modules, versions
#   memory.csv        one row per run: peak RSS, container peak memory, wall time, exit status
#   environment.txt   host, Docker and image details of each launch
#   logs/             one log per run
#   audit/            selected gene/sample IDs, soft-threshold tables, module sizes

set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
cd "$repo_dir"

THREADS=${THREADS:-32}
CPUSET=${CPUSET:-0-$((THREADS - 1))}
GENES=${GENES:-"2000 5000 8000 10000 15000 20000 25000 30000"}
REPLICATES=${REPLICATES:-"1 2 3"}
RESULTS_DIR=${RESULTS_DIR:-results}
IMAGE_REFBLAS=${IMAGE_REFBLAS:-dockerpjhuang/iwgcna:refblas}
IMAGE_OPENBLAS=${IMAGE_OPENBLAS:-dockerpjhuang/iwgcna:openblas_py}
INPUT=data/WGCNA_TPM_gene_by_sample.tsv

usage() { sed -n '9,12p' "$0" >&2; exit 1; }
[ $# -eq 1 ] || usage
case $1 in
  all) tools=(wgcna_refblas iwgcna_openblas pywgcna) ;;
  wgcna_refblas|iwgcna_openblas|pywgcna) tools=("$1") ;;
  *) usage ;;
esac

# ---- Checks -------------------------------------------------------------------------
command -v docker >/dev/null || { echo "ERROR: docker is not available." >&2; exit 1; }
if command -v sha256sum >/dev/null; then sha256sum -c data/SHA256SUMS
else shasum -a 256 -c data/SHA256SUMS; fi
ncpu=$(nproc)
if [ "$THREADS" -gt "$ncpu" ]; then
  echo "ERROR: THREADS=$THREADS but this host has $ncpu CPUs." >&2; exit 1
fi

image_for() {
  case $1 in
    wgcna_refblas) echo "$IMAGE_REFBLAS" ;;
    *)             echo "$IMAGE_OPENBLAS" ;;
  esac
}

command_for() {  # tool genes replicate out_dir
  case $1 in
    pywgcna) echo python  scripts/pywgcna_benchmark.py "$2" "$3" "$THREADS" "$INPUT" "$4" "$1" ;;
    *)       echo Rscript scripts/wgcna_benchmark.R    "$2" "$3" "$THREADS" "$INPUT" "$4" "$1" ;;
  esac
}

record_environment() {  # tool image out_dir
  {
    echo "===== $(date '+%Y-%m-%d %H:%M:%S') ====="
    echo "tool: $1"
    echo "image: $2"
    docker image inspect --format 'image id: {{.Id}}{{"\n"}}repo digests: {{.RepoDigests}}{{"\n"}}created: {{.Created}}' "$2"
    echo "threads: $THREADS; cpuset: $CPUSET; genes: $GENES; replicates: $REPLICATES"
    echo "host: $(uname -srm)"
    lscpu | grep -E '^(Model name|Socket\(s\)|Core\(s\) per socket|Thread\(s\) per core|CPU\(s\)):' || true
    grep MemTotal /proc/meminfo
    echo "docker: $(docker version --format 'client {{.Client.Version}}, server {{.Server.Version}}')"
    echo
  } >> "$3/environment.txt"
}

# ---- Benchmark loop -------------------------------------------------------------------
failed=0
for tool in "${tools[@]}"; do
  image=$(image_for "$tool")
  out_dir="$RESULTS_DIR/$tool"
  mkdir -p "$out_dir/logs" "$out_dir/audit"
  memory_file="$out_dir/memory.csv"
  [ -s "$memory_file" ] || \
    echo '"tool","threads","genes","replicate","peak_rss_kb","cgroup_peak_kb","wall_seconds","exit_status"' > "$memory_file"
  docker image inspect "$image" >/dev/null || { echo "ERROR: image $image not found (docker pull $image)." >&2; exit 1; }
  record_environment "$tool" "$image" "$out_dir"

  echo "=================================================="
  echo "Tool: $tool   Image: $image   Threads: $THREADS   CPUs: $CPUSET"
  echo "=================================================="

  for genes in $GENES; do
    for rep in $REPLICATES; do
      if awk -F',' -v g="$genes" -v r="$rep" '$3 == g && $4 == r && $8 == 0 { f = 1 } END { exit !f }' "$memory_file"; then
        echo "SKIP (already completed): $tool genes=$genes replicate=$rep"
        continue
      fi
      run_id="genes_${genes}_rep_${rep}"
      log_file="$out_dir/logs/$run_id.log"
      mem_tmp="$out_dir/logs/$run_id.memory.tmp"
      rm -f "$mem_tmp"
      echo "[$(date '+%Y-%m-%d %H:%M:%S')] START $tool genes=$genes replicate=$rep"

      set +e
      # shellcheck disable=SC2046  # the command words are split on purpose
      docker run --rm --init \
        --name "iwgcna_bench_${tool}_${run_id}" \
        --cpuset-cpus "$CPUSET" \
        --user "$(id -u):$(id -g)" \
        -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e MPLBACKEND=Agg \
        -e OPENBLAS_NUM_THREADS="$THREADS" -e OMP_NUM_THREADS="$THREADS" \
        -e MKL_NUM_THREADS="$THREADS" -e NUMEXPR_NUM_THREADS="$THREADS" \
        -e PYTHONHASHSEED=1241 \
        -v "$repo_dir:/workspace" -v "$repo_dir/data:/workspace/data:ro" \
        -w /workspace \
        "$image" \
        /usr/bin/python3 scripts/peak_memory.py "$mem_tmp" -- \
        $(command_for "$tool" "$genes" "$rep" "$out_dir") \
        > "$log_file" 2>&1
      status=$?
      set -e

      if [ -s "$mem_tmp" ]; then
        echo "\"$tool\",$THREADS,$genes,$rep,$(cat "$mem_tmp")" >> "$memory_file"
        cat "$mem_tmp" >> "$log_file"
      else  # the container did not start, or was killed before the wrapper finished
        echo "\"$tool\",$THREADS,$genes,$rep,NA,NA,NA,$status" >> "$memory_file"
      fi
      rm -f "$mem_tmp"

      if [ "$status" -eq 0 ]; then
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] DONE  $tool genes=$genes replicate=$rep"
      else
        failed=$((failed + 1))
        echo "[$(date '+%Y-%m-%d %H:%M:%S')] FAILED (exit $status) $tool genes=$genes replicate=$rep; see $log_file"
      fi
    done
  done
done

echo "Finished. Failed runs in this launch: $failed. Results: $RESULTS_DIR/"
[ "$failed" -eq 0 ]
