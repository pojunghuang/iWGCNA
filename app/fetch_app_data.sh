#!/usr/bin/env bash
# Restores the large data folders of the iWGCNA app that are not stored in git:
#   app/iWGCNA/Demo/      precomputed demo results (3.4 GB); the two GSE15459 input files are in git
#   app/iWGCNA/stringdb/  STRING protein-protein interaction tables (0.9 GB)
#
# They are copied out of the published web-application image and checked against
# app/iWGCNA/DATA_SHA256SUMS. Needed only to rebuild the app image from source.
#
# Usage:  bash app/fetch_app_data.sh
#         IMAGE=<image or digest> bash app/fetch_app_data.sh   (default dockerpjhuang/iwgcna:latest)
set -euo pipefail
cd "$(dirname "$0")/iWGCNA"

IMAGE=${IMAGE:-dockerpjhuang/iwgcna:latest}

if [[ -d Demo && -d stringdb ]] && sha256sum --quiet -c DATA_SHA256SUMS 2>/dev/null; then
    echo "Demo/ and stringdb/ are already present and match DATA_SHA256SUMS."
    exit 0
fi

docker image inspect "$IMAGE" >/dev/null 2>&1 || docker pull "$IMAGE"
cid=$(docker create "$IMAGE")
trap 'docker rm -f "$cid" >/dev/null' EXIT

for d in Demo stringdb; do
    echo "Copying $d/ from $IMAGE ..."
    rm -rf "$d.partial"
    docker cp "$cid:/root/iWGCNA/$d" "$d.partial"
    rm -rf "$d"
    mv "$d.partial" "$d"
done

sha256sum --quiet -c DATA_SHA256SUMS
echo "Demo/ and stringdb/ restored and verified."
