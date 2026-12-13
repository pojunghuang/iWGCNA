#!/usr/bin/env bash
# Creates r_env/local_pkgs/KEGG.db_1.0.tar.gz, which the R environment images install.
# The package contains KEGG pathway data, which may not be redistributed, so it is not
# stored in git. Two ways to obtain it:
#
#   bash r_env/get_kegg_db.sh            Copy the exact package used in the manuscript
#                                        (KEGG release of 2025-11-07) out of the published
#                                        image dockerpjhuang/iwgcna:refblas.
#   bash r_env/get_kegg_db.sh --rebuild  Build a new package from the current KEGG release
#                                        with createKEGGdb (YuLab-SMU). Enrichment results
#                                        can then differ from the manuscript.
#
# Users of the KEGG data must comply with the KEGG license (https://www.kegg.jp/kegg/legal.html).
set -euo pipefail
cd "$(dirname "$0")"

IMAGE=${IMAGE:-dockerpjhuang/iwgcna:refblas}
# KEGG organisms in the package used by iWGCNA
SPECIES='c("ath", "cel", "dme", "dre", "hsa", "mmu", "rno")'
OUT=local_pkgs/KEGG.db_1.0.tar.gz

docker image inspect "$IMAGE" >/dev/null 2>&1 || docker pull "$IMAGE"
mkdir -p local_pkgs

if [[ ${1:-} == --rebuild ]]; then
    docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD/local_pkgs:/out" -w /out \
        "$IMAGE" Rscript -e "createKEGGdb::create_kegg_db($SPECIES)"
else
    docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/local_pkgs:/out" "$IMAGE" \
        tar -C /usr/local/lib/R/site-library -czf /out/KEGG.db_1.0.tar.gz KEGG.db
fi

ls -l "$OUT"
