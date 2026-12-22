# iWGCNA

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25272036.svg)](https://doi.org/10.5281/zenodo.25272036)

**iWGCNA** is a web platform for integrative weighted gene co-expression network analysis (WGCNA). It is built on R WGCNA with an optimized BLAS library and adds module–trait analysis, hub-gene detection and multi-species functional enrichment.

This repository contains the code, Docker images and data for iWGCNA, described in the manuscript:

> Mu-Yun Xu, Sin-Hong Shih, Ching-Hsuan Lin, Pei-Yun Chen, Yi-Chun Chen, Cheng-Chi Yang, Chi-Ching Lee, Yuan-Ming Yeh, Wei-Hung Cheng, Po-Jung Huang. iWGCNA: a web server for accelerated co-expression network analysis with integrated hub gene prioritization and multi-module enrichment. Manuscript submitted.

The version described in the manuscript is release **v1.1.1** (Docker image `dockerpjhuang/iwgcna:1.1.0`), archived on Zenodo at [doi:10.5281/zenodo.25272036](https://doi.org/10.5281/zenodo.25272036) (this DOI covers all versions). Release v1.1.1 adds the demo input files to the repository; the application code and the Docker images are the same as in v1.1.0.

It contains:

- the source code of the iWGCNA Shiny web application;
- the Dockerfiles and lock files that rebuild the three published Docker images;
- the computational benchmark of WGCNA, PyWGCNA and iWGCNA (Supplementary Fig. S1, Supplementary Table S2);
- the cross-species functional enrichment validation (13 organisms).

## Quick start

Run the web application (Docker on x86_64 Linux, or Docker Desktop on macOS/Windows):

```bash
docker run --rm -p 3838:3838 dockerpjhuang/iwgcna
```

Then open <http://localhost:3838>. The image is about 6.6 GB to download.

## Run the demo

The demo reanalyses the gastric cancer dataset GSE15459 (192 tumours, 21,653 genes) following Liu *et al.* (2024), *J Cancer* 15:3284–96. The input files are in [`app/iWGCNA/Demo/`](app/iWGCNA/Demo):

- `GSE15459.tsv`: normalized expression matrix; first column gene symbols, one column per sample (GSM IDs).
- `GSE15459_trait.csv`: clinical traits of the samples (subtype, age, gender, Lauren classification, stage).

Start the application (Quick start above) or open the public server at <https://shiny.cgu.edu.tw/app/iWGCNA>, then:

1. **Home**: click **Run example analysis**. The demo expression data are loaded on the *1. Data Upload* page (normalized values, *Homo sapiens*). Click **STEP 2. Preprocessing**.
2. **2. Preprocessing**: keep the defaults (input values, no low-expression filtering, all genes) and click **Apply Preprocessing**. In the sample clustering tree, select the outlier **GSM387791** and click **Apply Removal**; 191 samples remain. Click **STEP 3. Network Construction**.
3. **3. Network Construction and Gene Module Detection**: keep the unsigned network and click **Evaluate Soft-Threshold Power**. With β = 10, minimum module size 30 and merge cut height 0.25 (the demo defaults, as in the published study), click **Construct Network**. With these settings the precomputed demo results are loaded instead of being recomputed. Click **STEP 4. Gene Module-Trait Association**.
4. **4. Module-Trait Association**: the demo traits are loaded automatically. Click **STEP 4b. Association Heatmap**, then **STEP 5. Hub Gene Identification**.
5. **5. Hub Gene Identification**: with module **salmon**, trait **Stage**, |MM| ≥ 0.8 and |GS| ≥ 0.2, click **Generate MM–GS Plot**; repeat with module **darkred**. Then open **Hub Gene Networks**, keep the defaults (top 15% kWithin, STRING 11.5 with score ≥ 900, top 15% PPI degree) and click **Generate Hub Gene Network**; select the **Connectivity vs PPI degree** view. Click **STEP 6. Functional Enrichment Analysis**.
6. **6. Functional Enrichment Analysis**: with modules salmon and darkred, GO (BP, MF, CC) and KEGG, click **Run Enrichment Analysis**.

Expected output:

| Step | Result |
|---|---|
| Network construction | 26 gene modules (excluding grey) |
| Module–trait association (Stage) | salmon r = 0.19 (*P* = 0.0096); darkred r = −0.18 (*P* = 0.013) |
| MM–GS screening | 12 hub genes in salmon and 2 in darkred (FBXL13, TMED6): all 14 hub genes reported by Liu *et al.* |
| Connectivity vs PPI degree | 7 genes in the top 15% of both: C1QA, C1QB, C1QC, FCER1G, HCK, ITGB2, TYROBP |
| Functional enrichment | module expression heatmaps with their GO and KEGG terms in one figure; 27 of 30 GO terms and 18 of 19 KEGG pathways of the original study are recovered |

Every plot and table can be downloaded from the page where it is shown. The **Tutorial** page of the application describes each step and its options.

## Repository layout

```
README.md                  this file
LICENSE                    MIT licence
CITATION.cff               citation metadata
build.sh                   builds all images: ./build.sh [all|refblas|openblas|openblas_py|app]
app/                       iWGCNA Shiny application        -> dockerpjhuang/iwgcna:latest
  Dockerfile
  Rprofile.site              shiny.port = 3838, shiny.host = 0.0.0.0
  fetch_app_data.sh          restores the large files of Demo/ and stringdb/ (not in git)
  iWGCNA/                    app.R, UI/, Server/, www/
    DATA_SHA256SUMS          checksums of Demo/ and stringdb/
r_env/                     R environment (build context shared by both BLAS variants)
  Dockerfile.refblas         R 4.5.2 + reference BLAS     -> dockerpjhuang/iwgcna:refblas
  Dockerfile.openblas        R 4.5.2 + OpenBLAS 0.3.31    -> dockerpjhuang/iwgcna:openblas (intermediate)
  renv.lock                  exact versions of every CRAN, Bioconductor 3.22 and GitHub package
  install_r_packages.R       restores renv.lock into the image
  local_pkgs/                R packages with no public source (see below)
  get_kegg_db.sh             creates local_pkgs/KEGG.db_1.0.tar.gz (not stored in git)
  verify_env_refblas.R       build-time check: package versions + no OpenBLAS
  verify_env_openblas.R      build-time check: package versions + R uses OpenBLAS
openblas_py/               adds Python + PyWGCNA           -> dockerpjhuang/iwgcna:openblas_py
  Dockerfile
  requirements.lock          exact versions of every pip package
  verify_pywgcna.py          build-time check: versions, BLAS linkage, small PyWGCNA run
benchmark/                 runtime and memory benchmark (see benchmark/README.md)
functional_enrichment/     cross-species enrichment validation (see functional_enrichment/README.md)
logs/                      build logs of the published images
```

## Docker images

| Image | Purpose | Contents | BLAS / LAPACK |
|---|---|---|---|
| `dockerpjhuang/iwgcna:1.1.0` (also `:latest`) | Web application | `openblas_py` + iWGCNA Shiny app and its data; starts the app on port 3838 | OpenBLAS 0.3.31 (pthread) |
| `dockerpjhuang/iwgcna:openblas_py` | Benchmark, functional enrichment | R 4.5.2, 375 pinned R packages, Python 3.13, PyWGCNA 2.2.1 | OpenBLAS 0.3.31 (pthread), shared by R and numpy |
| `dockerpjhuang/iwgcna:refblas` | Benchmark | R 4.5.2, the same 375 R packages, no Python | Reference BLAS/LAPACK 3.12.1 (netlib) |

Digests of the images used in the manuscript:

| Image | Digest |
|---|---|
| `dockerpjhuang/iwgcna:1.1.0` | `sha256:2f489fb6e6ace57e88e7b6baaaec19546d42cc39dd1930fe462099f4162ee6b5` |
| `dockerpjhuang/iwgcna:openblas_py` | `sha256:3478340767d52cdc56a471e8a12c5f46c0959730bb0edd9c74e73dc2e827ded7` |
| `dockerpjhuang/iwgcna:refblas` | `sha256:5695e3cf233c10adc79ef9d1c08b18266647ed99a2cfc938b70b4602b6a73412` |

To use exactly these images: `docker pull dockerpjhuang/iwgcna@sha256:<digest>`.

The two benchmark images differ only in the BLAS library (plus Python in `openblas_py`). R version, R package versions, compiler and system libraries are identical.

```
dockerpjhuang/iwgcna:refblas      <- r_env/Dockerfile.refblas
dockerpjhuang/iwgcna:openblas     <- r_env/Dockerfile.openblas      (intermediate, not published)
  └─ dockerpjhuang/iwgcna:openblas_py   <- openblas_py/Dockerfile
       └─ dockerpjhuang/iwgcna:latest   <- app/Dockerfile
```

### Verify an image

```bash
docker run --rm dockerpjhuang/iwgcna:refblas     Rscript /opt/iwgcna/verify_env.R
docker run --rm dockerpjhuang/iwgcna:openblas_py Rscript /opt/iwgcna/verify_env.R
docker run --rm dockerpjhuang/iwgcna:openblas_py python /opt/pywgcna-check/verify_pywgcna.py
```

Expected R output:

```
R version 4.5.2 (2025-10-31)
BLAS:    /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1                      (refblas)
BLAS:    /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3               (openblas_py)
Packages checked: 375, mismatched/missing: 0
Environment OK
```

## Rebuild the images from source

Requirements:

- Docker 23 or later (BuildKit), on an x86_64 (amd64) Linux host
- Internet access during the build (snapshot.debian.org, CRAN, Bioconductor, GitHub, PyPI)
- About 40 GB of free disk space

Two inputs are not stored in git and must be created first:

```bash
bash r_env/get_kegg_db.sh        # KEGG.db package (KEGG data may not be redistributed)
bash app/fetch_app_data.sh       # app/iWGCNA/Demo and app/iWGCNA/stringdb (4.3 GB)
```

Both scripts copy the files out of the published images. `r_env/get_kegg_db.sh --rebuild` builds a new KEGG.db from the current KEGG release instead; KEGG enrichment results can then differ from the manuscript.

Then build:

```bash
./build.sh                    # all images, in dependency order
./build.sh refblas            # a single image
MAKE_JOBS=32 ./build.sh       # more parallel compile jobs
```

All R packages are compiled from source; each R environment takes about 1 to 2 hours. Each image runs its verification scripts during the build, so a build that finishes has passed them. Equivalent manual commands:

```bash
docker build -f r_env/Dockerfile.refblas  -t dockerpjhuang/iwgcna:refblas  r_env
docker build -f r_env/Dockerfile.openblas -t dockerpjhuang/iwgcna:openblas r_env
docker build -t dockerpjhuang/iwgcna:openblas_py openblas_py
docker build -t dockerpjhuang/iwgcna app
```

### How the environment is pinned

| Component | Pinned by |
|---|---|
| Base image | `r-base:4.5.2` (Rocker), by digest `sha256:c84d2d97…a02` |
| System packages (including OpenBLAS, reference BLAS, compilers) | Debian snapshot `20260331T000000Z` (snapshot.debian.org) |
| R packages | `r_env/renv.lock` (CRAN, Bioconductor 3.22, GitHub commit SHAs) |
| R packages with no public source | `r_env/local_pkgs/` |
| Python scientific stack | Debian package versions in `openblas_py/Dockerfile` |
| PyWGCNA and other pip packages | `openblas_py/requirements.lock`, installed with `--no-deps`, then `pip check` |

PyWGCNA 2.2.1 does not cap its dependency versions; with pandas 3.x or numpy 2.5 it fails, so every Python package is pinned.

### Local R packages (`r_env/local_pkgs/`)

- **ClusterGVis 0.1.4**: source tarball from <https://github.com/junjunlab/ClusterGVis/releases/tag/V0.1.4> (MIT licence).
- **org.Tvaginalis.eg.db 0.1**: custom OrgDb for *Trichomonas vaginalis*, built with AnnotationForge from TrichDB (TvDB) release 68.
- **KEGG.db 1.0** (not in git): built on 2025-11-07 with `createKEGGdb` (YuLab-SMU/createKEGGdb) for *A. thaliana*, *C. elegans*, *D. melanogaster*, *D. rerio*, *H. sapiens*, *M. musculus* and *R. norvegicus*. KEGG changes over time, so the built package is kept in the images to keep enrichment results fixed. Create it with `r_env/get_kegg_db.sh`.

## Application data

| Path | Size | In git | Contents |
|---|---|---|---|
| `app/iWGCNA/Demo/GSE15459.tsv` | 36 MB | yes | demo input: normalized expression of 21,653 genes in 192 gastric tumors (GEO GSE15459) |
| `app/iWGCNA/Demo/GSE15459_trait.csv` | 5 KB | yes | demo input: clinical traits of the 192 samples (subtype, age, gender, Lauren classification, stage) |
| `app/iWGCNA/Demo/demo_*.RDS` | 3.4 GB | no | precomputed demo results |
| `app/iWGCNA/stringdb/` | 862 MB | no | STRING v11.5, v12.0 and v12.5 identifier maps and protein–protein interaction tables for 14 organisms (`<taxid>_<version>_map.RDS`, `<taxid>_<version>_<score>_ppi.RDS`) |
| `app/iWGCNA/www/` | 3.1 MB | yes | images and styles of the web interface |

`Demo/` and `stringdb/` are included in the `dockerpjhuang/iwgcna` image and are restored by `app/fetch_app_data.sh`; `app/iWGCNA/DATA_SHA256SUMS` lists their checksums.

## Benchmark and functional enrichment validation

- [`benchmark/`](benchmark/README.md): runtime and peak memory of R WGCNA (reference BLAS), PyWGCNA and iWGCNA on 2,000–30,000 genes from 100 ENCODE RNA-seq samples, 3 replicates each. Produces Supplementary Fig. S1 and Supplementary Table S2 of the manuscript; the scripts and output files keep their earlier names (Figure 2, Supplementary Table S1).
- [`functional_enrichment/`](functional_enrichment/README.md): STRING-based GO and KEGG enrichment for gene lists from 13 organisms, run in `dockerpjhuang/iwgcna:openblas_py`, with expected outputs.

## Availability and requirements

- **Project name:** iWGCNA
- **Project home page:** <https://github.com/pojunghuang/iWGCNA>
- **Version:** v1.1.1
- **Archived version:** Zenodo, [doi:10.5281/zenodo.25272036](https://doi.org/10.5281/zenodo.25272036)
- **Docker images:** <https://hub.docker.com/r/dockerpjhuang/iwgcna>
- **Operating system(s):** platform independent (Docker); images are built for linux/amd64
- **Programming languages:** R, Python, Bash
- **Other requirements:** Docker 23 or later; for rebuilding, see above
- **License:** MIT

## Data sources and licences

The code in this repository is released under the [MIT licence](LICENSE). Data bundled with the application or used by the analyses keep their own terms:

- STRING (protein–protein interactions, enrichment): CC BY 4.0, <https://string-db.org>
- GEO GSE15459 (demo data): <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15459>. In the expression file distributed with the original study, spreadsheet software had turned 13 gene symbols into dates. The demo file restores them (1-Mar to 11-Mar → MARCH1 to MARCH11, 15-Sep → SEP15, 1-Dec → DEC1); expression values are unchanged.
- ENCODE (benchmark input): ENCODE data use policy, <https://www.encodeproject.org/help/citing-encode/>
- KEGG (KEGG.db in the images): KEGG licence, <https://www.kegg.jp/kegg/legal.html>
- TrichDB (org.Tvaginalis.eg.db): <https://trichdb.org>

## Citation

If you use iWGCNA, please cite this repository; see [`CITATION.cff`](CITATION.cff). The citation will be updated when the manuscript is published.
