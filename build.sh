#!/usr/bin/env bash
# Builds the iWGCNA Docker images.
#
#   dockerpjhuang/iwgcna:refblas      R 4.5.2 + reference BLAS/LAPACK (netlib)       [benchmark]
#   dockerpjhuang/iwgcna:openblas     R 4.5.2 + OpenBLAS 0.3.31 (intermediate, parent of openblas_py)
#   dockerpjhuang/iwgcna:openblas_py  openblas + Python 3.13 + PyWGCNA 2.2.1          [benchmark]
#   dockerpjhuang/iwgcna:latest       openblas_py + iWGCNA Shiny app                   [web app]
#
# Usage:  ./build.sh [all|refblas|openblas|openblas_py|app] ...     (default: all)
#         MAKE_JOBS=<n> ./build.sh      parallel compile jobs for R packages (default 16)
#         REPO=<name> ./build.sh        image repository (default dockerpjhuang/iwgcna)
set -euo pipefail
cd "$(dirname "$0")"
REPO=${REPO:-dockerpjhuang/iwgcna}
JOBS=${MAKE_JOBS:-16}
targets=("${@:-all}")
[[ ${targets[*]} == all ]] && targets=(refblas openblas openblas_py app)

for t in "${targets[@]}"; do
  case $t in
    refblas|openblas)
      docker build --build-arg MAKE_JOBS="$JOBS" -f r_env/Dockerfile."$t" -t "$REPO:$t" r_env ;;
    openblas_py)
      docker build --build-arg BASE_IMAGE="$REPO:openblas" -t "$REPO:openblas_py" openblas_py ;;
    app)
      docker build --build-arg BASE_IMAGE="$REPO:openblas_py" -t "$REPO:latest" app ;;
    *) echo "unknown target: $t" >&2; exit 1 ;;
  esac
done
