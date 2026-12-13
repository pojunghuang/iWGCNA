# Container images

The benchmarks run in Docker images published on Docker Hub. The Dockerfiles, pinned package
lists (`renv.lock`, `requirements.lock`) and build logs of the images are in the same
repository ([`../../r_env`](../../r_env), [`../../openblas_py`](../../openblas_py),
[`../../logs`](../../logs)).

| Image | Contents | Used for (tool label) |
| --- | --- | --- |
| `dockerpjhuang/iwgcna:refblas` | R 4.5.2 and 375 pinned R packages (including WGCNA 1.74); reference BLAS/LAPACK 3.12.1 (netlib, single-threaded) | `wgcna_refblas` |
| `dockerpjhuang/iwgcna:openblas_py` | The same R environment with OpenBLAS 0.3.31 (pthread), plus Python 3.13, numpy 2.3.5, scipy 1.16.3, PyWGCNA 2.2.1; numpy uses the same OpenBLAS | `iwgcna_openblas`, `pywgcna` |

Both images are built from `r-base:4.5.2` (pinned by digest) with Debian packages from
snapshot.debian.org `20260331T000000Z`. Apart from the BLAS library (and Python, which the R
runs do not use), the R environments are identical: same R, same compiler, same package
versions.

## Download

```bash
docker pull dockerpjhuang/iwgcna:refblas
docker pull dockerpjhuang/iwgcna:openblas_py
```

Digests of the images used for the results in the manuscript:

| Image | Digest |
| --- | --- |
| `dockerpjhuang/iwgcna:refblas` | `sha256:5695e3cf233c10adc79ef9d1c08b18266647ed99a2cfc938b70b4602b6a73412` |
| `dockerpjhuang/iwgcna:openblas_py` | `sha256:3478340767d52cdc56a471e8a12c5f46c0959730bb0edd9c74e73dc2e827ded7` |

To run the benchmark with images pinned by digest:

```bash
IMAGE_REFBLAS=dockerpjhuang/iwgcna@sha256:5695e3cf233c10adc79ef9d1c08b18266647ed99a2cfc938b70b4602b6a73412 \
IMAGE_OPENBLAS=dockerpjhuang/iwgcna@sha256:3478340767d52cdc56a471e8a12c5f46c0959730bb0edd9c74e73dc2e827ded7 \
bash run/run_benchmark.sh all
```

## Check an image

```bash
docker run --rm dockerpjhuang/iwgcna:refblas     Rscript /opt/iwgcna/verify_env.R
docker run --rm dockerpjhuang/iwgcna:openblas_py Rscript /opt/iwgcna/verify_env.R
docker run --rm dockerpjhuang/iwgcna:openblas_py python /opt/pywgcna-check/verify_pywgcna.py
```

## Singularity / Apptainer

On systems without Docker, the images can be converted, for example
`apptainer build iwgcna_refblas.sif docker://dockerpjhuang/iwgcna:refblas`. The launcher
`run/run_benchmark.sh` uses Docker; with Apptainer, run the same commands it prints with
`apptainer exec`.
