#!/usr/bin/env bash
# Run the cross-species functional enrichment validation in the iWGCNA
# OpenBLAS/Python image. Needs Docker and internet access to STRING.
#
# Usage: bash run/run_functional_enrichment.sh
# Environment variables:
#   IMAGE        Docker image (default dockerpjhuang/iwgcna:openblas_py)
#   RESULTS_DIR  output directory relative to the repository (default results)
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${repo_dir}"

IMAGE="${IMAGE:-dockerpjhuang/iwgcna:openblas_py}"
RESULTS_DIR="${RESULTS_DIR:-results}"

(cd data && sha256sum --quiet -c SHA256SUMS)

if ! docker image inspect "${IMAGE}" >/dev/null 2>&1; then
    docker pull "${IMAGE}"
fi

mkdir -p "${RESULTS_DIR}"

{
    echo "date: $(date -Iseconds)"
    echo "image: ${IMAGE}"
    echo "image_id: $(docker image inspect --format '{{.Id}}' "${IMAGE}")"
    echo "image_digest: $(docker image inspect --format '{{join .RepoDigests ","}}' "${IMAGE}")"
    echo "docker: $(docker version --format '{{.Server.Version}}')"
    echo "host: $(uname -srm)"
} > "${RESULTS_DIR}/environment.txt"

docker run --rm --init \
    --user "$(id -u):$(id -g)" \
    -e HOME=/tmp \
    -v "${repo_dir}:/workspace" \
    -v "${repo_dir}/data:/workspace/data:ro" \
    -w /workspace \
    "${IMAGE}" \
    Rscript scripts/species_validation.R "${RESULTS_DIR}" \
    2>&1 | tee "${RESULTS_DIR}/validation.log"

# Record the STRING files that were downloaded and used.
(cd "${RESULTS_DIR}/string_cache" && sha256sum -- *.gz > ../string_files.sha256)

echo "Results: ${RESULTS_DIR}/"
