# iWGCNA benchmark

This folder of the [iWGCNA repository](../README.md) contains the code, input data and container information to reproduce the computational
benchmark (runtime and peak memory) of **WGCNA**, **PyWGCNA** and **iWGCNA**
reported in the GigaScience Technical Note:

> Mu-Yun Xu, Sin-Hong Shih, Ching-Hsuan Lin, Pei-Yun Chen, Yi-Chun Chen, Cheng-Chi Yang, Chi-Ching Lee, Yuan-Ming Yeh, Wei-Hung Cheng, Po-Jung Huang. iWGCNA: a high-performance platform for integrative gene co-expression network analysis. *GigaScience* (submitted). DOI: [to be added]

The summarized results are provided in Supplementary Table S3 of the article.

## Folder structure

```
benchmark/
├── README.md                      This file
├── data/
│   ├── WGCNA_TPM_gene_by_sample.tsv   Input matrix: 59,526 genes × 100 ENCODE RNA-seq samples (TPM)
│   ├── sample_manifest.tsv            ENCODE file accessions and download URLs (Table S3c)
│   ├── SHA256SUMS                     Checksum of the input matrix
│   ├── encode_raw/                    Downloaded ENCODE files (created by build_input_matrix.sh; not tracked)
│   └── README.md
├── scripts/
│   ├── build_input_matrix.sh          Download the ENCODE files and rebuild the input matrix
│   ├── wgcna_benchmark.R              R WGCNA benchmark, one run (used for WGCNA and iWGCNA)
│   ├── pywgcna_benchmark.py           PyWGCNA benchmark, one run
│   ├── peak_memory.py                 Records peak memory of a run inside the container
│   ├── summarize_results.R            Mean and SD per tool and gene-set size
│   ├── make_table_s3.py               Builds Supplementary Table S3 (Excel) from results/
│   ├── plot_figure2.R                 Draws Figure 2 (runtime, speedup, peak memory) from results/
│   └── templates/                     Layout and styles of Supplementary Table S3
├── run/
│   └── run_benchmark.sh               Launcher: runs every tool, gene-set size and replicate
├── containers/
│   └── README.md                      The Docker images, how to get and check them
└── results/                           Benchmark outputs are written here (not tracked)
```

## Benchmark design

| Tool label | Software | Docker image | BLAS / LAPACK | Script |
| --- | --- | --- | --- | --- |
| `wgcna_refblas` | WGCNA 1.74 (R 4.5.2) | `dockerpjhuang/iwgcna:refblas` | Reference BLAS/LAPACK 3.12.1 | `scripts/wgcna_benchmark.R` |
| `iwgcna_openblas` | iWGCNA: WGCNA 1.74 (R 4.5.2) with OpenBLAS | `dockerpjhuang/iwgcna:openblas_py` | OpenBLAS 0.3.31 (pthread) | `scripts/wgcna_benchmark.R` |
| `pywgcna` | PyWGCNA 2.2.1 (Python 3.13) | `dockerpjhuang/iwgcna:openblas_py` | OpenBLAS 0.3.31 (pthread), via numpy 2.3.5 | `scripts/pywgcna_benchmark.py` |

The two R tools run the same script with the same R and package versions; only the BLAS
library differs. iWGCNA and PyWGCNA run in the same image, on the same OpenBLAS library.

- Input: 100 ENCODE RNA-seq samples (TPM), genes ranked by variance.
- Gene-set sizes: 2,000, 5,000, 8,000, 10,000, 15,000, 20,000, 25,000, 30,000.
- Three replicates per tool and gene-set size, run one at a time.
- 32 threads: WGCNA threads, `OPENBLAS_NUM_THREADS` and `OMP_NUM_THREADS` are all set to 32,
  and each container is limited to 32 CPUs (`docker run --cpuset-cpus 0-31`).
- Runtime is measured inside each script for three stages: preprocessing, soft-threshold
  selection and network construction/module detection (reading the input file is not timed).
- Peak memory is measured inside the container by `scripts/peak_memory.py`: the maximum
  resident set size of the analysis process (the value GNU `time -f %M` reports), and the
  peak memory of the whole container (cgroup v2 `memory.peak`).
- Original hardware: dual Intel Xeon Silver 4114 (2.20 GHz, 40 logical CPUs), 266 GiB RAM.

### Analysis parameters (identical in R and Python)

| Step | R WGCNA (`wgcna_benchmark.R`) | PyWGCNA (`pywgcna_benchmark.py`) |
| --- | --- | --- |
| Gene filter | `goodSamplesGenes`, then top-N genes by variance (ties: input order) | Same variance tolerance as `goodSamplesGenes`, then top-N by variance (stable sort) |
| Power vector | 1–10, 12–30 (step 2) | same |
| Soft threshold | `pickSoftThreshold`, signed network, `blockSize = N` | `WGCNA.pickSoftThreshold`, signed network, `blockSize = N` |
| Power selection | lowest power with signed R² = −sign(slope) × SFT.R.sq > 0.85 | same rule, applied to PyWGCNA's fit table (PyWGCNA's own `MeanCut` rule is not used) |
| Adjacency | signed: ((1 + cor) / 2)^power | same |
| TOM | signed, `TOMDenom = "min"` | same |
| Clustering | average linkage on 1 − TOM, one block of N genes | average linkage on 1 − TOM (rounded to 8 decimals, as in PyWGCNA `findModules`) |
| Tree cut | `cutreeHybrid`: `deepSplit = 2`, cut height 0.995, `minModuleSize = 30`, PAM stage on, `pamRespectsDendro = FALSE`* | same |
| Module merging | eigengene dissimilarity < 0.25 (`mergeCutHeight`) | same (`mergeCloseModules(cutHeight = 0.25)`) |
| Random seed | 1241 | 1241 |
| Output | module labels and eigengenes | module colors and eigengenes |

\* The WGCNA default is `pamRespectsDendro = TRUE`. PyWGCNA 2.2.1 fails with `TRUE` (an
error in the PAM stage of its `cutreeHybrid`, the reason PyWGCNA `findModules` uses `FALSE`),
so `FALSE` is used in both languages.

One algorithmic difference remains, because PyWGCNA has no equivalent: R
`blockwiseModules` also checks module membership after the tree cut (genes with eigengene
correlation below `minKMEtoStay = 0.3` are unassigned, modules whose core has
`minCoreKME < 0.5` are removed, and genes are reassigned to a closer module with
`reassignThreshold = 1e-6`). These are the WGCNA defaults and are kept, so that WGCNA and
iWGCNA run the way users run them.

The selected gene IDs are recorded for every run, and `scripts/summarize_results.R` checks
that all three tools analysed exactly the same genes.

### Repeated run

In the original benchmark one run was an outlier and was run a second time: PyWGCNA,
25,000 genes, replicate 1 took 2,856 s (2,041 s of it in soft-threshold selection), against
953 and 1,125 s for replicates 2 and 3. The second run took 960 s and gave the same genes,
soft-threshold table, selected power and modules. Supplementary Table S3 and Figure 2 use the
second run; the note of Table S3a and S3d describes it.

To repeat a run, move its rows out of `timings.csv` and `memory.csv` (the launcher skips runs
that are already recorded) and run, for example,
`GENES=25000 REPLICATES=1 bash run/run_benchmark.sh pywgcna`. Keep the first run's record in
`results/<tool>/superseded/<run>/`, with its `timings.csv` row as `timings_row.csv` (no
header); `scripts/make_table_s3.py` reads it to write the table note.

## Requirements

- x86-64 Linux with at least 32 CPUs, and enough RAM for the largest gene set (one
  30,000 × 30,000 double-precision matrix is 7.2 GB, and PyWGCNA holds several at once;
  the original runs used a host with 266 GiB)
- Bash
- [Docker](https://docs.docker.com/engine/install/) 20.10 or later, run by a user who may
  start containers
- cgroup v2 (default on current Linux distributions) for the container peak-memory value

```bash
bash --version
docker --version
nproc
```

## Reproduce the benchmarks

1. Clone the repository:

   ```bash
   git clone https://github.com/pojunghuang/iWGCNA.git
   cd iWGCNA/benchmark
   ```

2. Download the two Docker images (see [`containers/README.md`](containers/README.md)):

   ```bash
   docker pull dockerpjhuang/iwgcna:refblas
   docker pull dockerpjhuang/iwgcna:openblas_py
   ```

3. Check the input matrix:

   ```bash
   sha256sum -c data/SHA256SUMS
   ```

   To rebuild it from the original ENCODE files instead (downloads about
   1.1 GB and checks the result against the same checksum):

   ```bash
   bash scripts/build_input_matrix.sh
   ```

4. Run the benchmark (the three tools one after another):

   ```bash
   bash run/run_benchmark.sh all
   ```

   or one tool at a time:

   ```bash
   bash run/run_benchmark.sh wgcna_refblas
   bash run/run_benchmark.sh iwgcna_openblas
   bash run/run_benchmark.sh pywgcna
   ```

   Do not run launchers in parallel. Settings can be changed with environment variables,
   for example `THREADS=16`, `CPUSET=0-15`, `GENES="2000 5000"`, `REPLICATES="1"`; see the
   header of `run/run_benchmark.sh`.

5. Summarize:

   ```bash
   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/workspace" -w /workspace \
     dockerpjhuang/iwgcna:refblas Rscript scripts/summarize_results.R
   ```

6. Build Supplementary Table S3 (needs Python 3 with `openpyxl`, `pip install openpyxl`):

   ```bash
   python3 scripts/make_table_s3.py        # writes results/Supplementary_Table_S3.xlsx
   ```

   S3a: mean ± SD of total runtime and peak memory, and speedup vs WGCNA, per software and
   gene-set size; S3b: every replicate; S3c: the ENCODE files used; S3d: mean ± SD of each
   timed stage (preprocessing, soft threshold, network), selected power and number of modules.

7. Draw Figure 2 (600 dpi TIFF with LZW compression, plus PDF and PNG):

   ```bash
   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD:/workspace" -w /workspace \
     dockerpjhuang/iwgcna:refblas Rscript scripts/plot_figure2.R
   ```

   (A) total runtime (log2 seconds), (B) speedup relative to R WGCNA, (C) peak memory
   (GiB, mean ± SD). Values are the same means as in Supplementary Table S3a.

The launcher can be run from any directory. Runs already recorded as successful are
skipped, so an interrupted launcher can be restarted. Outputs:

| File | Content |
| --- | --- |
| `results/<tool>/timings.csv` | Per run: stage wall-clock and CPU times, selected power, number of modules, gene/sample ID checksums, software and BLAS versions |
| `results/<tool>/memory.csv` | Per run: peak RSS (kB), container peak memory (kB), wall time, exit status |
| `results/<tool>/environment.txt` | Host CPU and memory, Docker version, image ID and digest of each launch |
| `results/<tool>/logs/` | One log per run |
| `results/<tool>/audit/` | Selected gene and sample IDs, soft-threshold tables, module sizes |
| `results/summary.csv` | Mean and SD per tool and gene-set size (Supplementary Table S3) |
| `results/all_runs.csv` | Every run, timings joined with memory |
| `results/gene_set_check.csv` | Whether all tools used the same genes at each size |
| `results/Supplementary_Table_S3.xlsx` | Supplementary Table S3a–d |
| `results/Figure2.tiff` (`.pdf`, `.png`) | Figure 2 |

## Data availability

The input matrix was built from 100 ENCODE RNA-seq gene quantification files;
accessions and download URLs are in `data/sample_manifest.tsv`, and
`scripts/build_input_matrix.sh` rebuilds the matrix from them. The Docker images are on
Docker Hub (`dockerpjhuang/iwgcna`); their Dockerfiles are in the same repository
([`../r_env`](../r_env), [`../openblas_py`](../openblas_py)), and a snapshot of the repository
is archived in [GigaDB, DOI to be added].

## Licence

Code in this repository is released under the [MIT licence](../LICENSE). ENCODE
data are subject to the [ENCODE data use policy](https://www.encodeproject.org/help/citing-encode/).

## Citation

If you use this code, please cite the article above (see
[`CITATION.cff`](../CITATION.cff)).
