#!/usr/bin/env python3
"""PyWGCNA benchmark: one run (one gene-set size, one replicate).

Runs in dockerpjhuang/iwgcna:openblas_py (Python 3.13, PyWGCNA 2.2.1, numpy on OpenBLAS 0.3.31).
Launched by run/run_benchmark.sh; see README.md.

Usage:
  python scripts/pywgcna_benchmark.py <genes> <replicate> <threads> <input_tsv> <out_dir> [tool_label]

Timed stages (wall clock, time.perf_counter); reading the input file is not timed:
  preprocess  goodSamplesGenes-equivalent filter + keep the <genes> genes with the highest variance
  sft         WGCNA.pickSoftThreshold (signed network, powers 1-10, 12-30 by 2)
  network     adjacency, TOM, average-linkage clustering, cutreeHybrid, mergeCloseModules,
              module eigengenes (the steps of PyWGCNA's WGCNA.findModules, with the parameters
              of R's blockwiseModules; see README.md)

Writes (appends) one row to <out_dir>/timings.csv, and audit files to <out_dir>/audit/: the
selected gene and sample IDs, the soft-threshold table and the module sizes. The analysis
parameters are kept identical to scripts/wgcna_benchmark.R.
"""
import os
import sys

if len(sys.argv) not in (6, 7):
    sys.exit("usage: pywgcna_benchmark.py <genes> <replicate> <threads> <input_tsv> <out_dir> [tool_label]")
GENE_NUM, REPLICATE, THREAD_NUM = (int(v) for v in sys.argv[1:4])
INPUT_FILE, OUT_DIR = sys.argv[4], sys.argv[5]
TOOL = sys.argv[6] if len(sys.argv) == 7 else "pywgcna"

# Thread counts must be set before numpy is imported
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = str(THREAD_NUM)
os.environ.setdefault("MPLBACKEND", "Agg")

import csv
import gc
import hashlib
import importlib.metadata
import json
import platform
import random
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform
from threadpoolctl import threadpool_info
from PyWGCNA import WGCNA

# ---- Analysis parameters (shared with scripts/wgcna_benchmark.R) ---------------------
SEED = 1241
POWER_VECTOR = list(range(1, 11)) + list(range(12, 31, 2))
NETWORK_TYPE = "signed"
TOM_TYPE = "signed"
RSQUARED_CUT = 0.85       # lowest power with signed R^2 = -sign(slope) * SFT.R.sq > 0.85
MIN_MODULE_SIZE = 30
MERGE_CUT_HEIGHT = 0.25
DEEP_SPLIT = 2
DETECT_CUT_HEIGHT = 0.995  # R blockwiseModules default; PyWGCNA's own default is data-dependent
# PyWGCNA 2.2.1 cutreeHybrid fails with pamRespectsDendro=True (a bug in its PAM stage);
# False is PyWGCNA findModules' default and is also used in the R script.
PAM_RESPECTS_DENDRO = False

TIMINGS_FILE = Path(OUT_DIR) / "timings.csv"
AUDIT_DIR = Path(OUT_DIR) / "audit"
PREFIX = f"genes_{GENE_NUM}_rep_{REPLICATE}"


def write_result(result):
    result["timestamp"] = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    exists = TIMINGS_FILE.exists() and TIMINGS_FILE.stat().st_size > 0
    if exists:
        with open(TIMINGS_FILE, newline="") as handle:
            if next(csv.reader(handle), []) != list(result):
                raise ValueError(f"{TIMINGS_FILE} has a different set of columns; use a new output folder.")
    with open(TIMINGS_FILE, "a", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(result), quoting=csv.QUOTE_NONNUMERIC)
        if not exists:
            writer.writeheader()
        writer.writerow(result)


def sha256_lines(ids):
    return hashlib.sha256("".join(f"{i}\n" for i in ids).encode()).hexdigest()


def write_lines(path, ids):
    path.write_text("".join(f"{i}\n" for i in ids))


class Timer:
    """Wall-clock and process CPU time (all threads) of a block."""
    def __enter__(self):
        self.wall, self.cpu = time.perf_counter(), time.process_time()
        return self

    def __exit__(self, *exc):
        self.elapsed = time.perf_counter() - self.wall
        self.cpu_time = time.process_time() - self.cpu
        return False


def main():
    random.seed(SEED)
    np.random.seed(SEED)
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    blas = [i for i in threadpool_info() if i["user_api"] == "blas"]
    blas_name = ";".join(f"{i['internal_api']} {i['version']}" for i in blas)

    result = dict(
        tool=TOOL, threads=THREAD_NUM, requested_genes=GENE_NUM, actual_genes="",
        samples="", replicate=REPLICATE, selected_power="", modules="", status="started",
        preprocess_elapsed="", sft_elapsed="", network_elapsed="", total_elapsed="",
        preprocess_cpu="", sft_cpu="", network_cpu="",
        gene_ids_sha256="", sample_ids_sha256="",
        language_version=f"Python {platform.python_version()}",
        wgcna_version=f"PyWGCNA {importlib.metadata.version('PyWGCNA')}",
        blas=blas_name, lapack=f"numpy {np.__version__}; scipy {scipy.__version__}",
        input_file=INPUT_FILE, error="", timestamp="",
    )
    stage = "startup"
    try:
        print("=" * 60)
        print(f"PyWGCNA benchmark: {TOOL}")
        print(f"Threads: {THREAD_NUM}; genes: {GENE_NUM}; replicate: {REPLICATE}")
        print(f"Input: {INPUT_FILE}; output: {OUT_DIR}")
        print(f"{result['language_version']}; {result['wgcna_version']}; {result['lapack']}")
        print("BLAS:", json.dumps(blas, indent=2))
        affinity = sorted(os.sched_getaffinity(0))
        print(f"CPU affinity ({len(affinity)} CPUs): {affinity}")
        if len(affinity) < THREAD_NUM:
            raise RuntimeError(f"Only {len(affinity)} CPUs are available; {THREAD_NUM} requested.")
        print("=" * 60, flush=True)

        # Reading the file is not timed (same scope as the R script)
        stage = "read_input"
        raw = pd.read_csv(INPUT_FILE, sep="\t", header=0, index_col=0, dtype={"gene_id": str})
        if raw.index.hasnans or raw.index.duplicated().any():
            raise ValueError("Gene IDs must be non-missing and unique.")
        raw = raw.astype(np.float64)
        if not np.isfinite(raw.to_numpy()).all():
            raise ValueError("Non-finite expression values found.")
        print(f"Original genes: {raw.shape[0]}; samples: {raw.shape[1]}")

        gc.collect()
        stage = "preprocess"
        with Timer() as t_pre:
            # Equivalent of R goodSamplesGenes() for complete, finite data: drop genes whose
            # variance is not above (1e-10 * max|x|)^2. No sample is removed (no missing data).
            tol = 1e-10 * np.max(np.abs(raw.to_numpy()))
            variance = raw.var(axis=1, ddof=1)
            variance = variance[np.isfinite(variance) & (variance > tol ** 2)]
            if len(variance) < GENE_NUM:
                raise ValueError(f"Only {len(variance)} eligible genes; requested {GENE_NUM}.")
            # highest variance first; ties keep the input order (as R's order())
            selected = variance.sort_values(ascending=False, kind="mergesort").index[:GENE_NUM]
            dat_expr = raw.loc[selected].T.copy()
        del raw
        result.update(actual_genes=dat_expr.shape[1], samples=dat_expr.shape[0],
                      preprocess_elapsed=t_pre.elapsed, preprocess_cpu=t_pre.cpu_time)
        print(f"Eligible genes: {len(variance)}; final genes: {dat_expr.shape[1]}; samples: {dat_expr.shape[0]}")

        # Audit files are written outside the timed intervals
        write_lines(AUDIT_DIR / f"{PREFIX}.gene_ids.txt", dat_expr.columns)
        write_lines(AUDIT_DIR / f"{PREFIX}.sample_ids.txt", dat_expr.index)
        result["gene_ids_sha256"] = sha256_lines(dat_expr.columns)
        result["sample_ids_sha256"] = sha256_lines(dat_expr.index)

        gc.collect()
        stage = "sft"
        with Timer() as t_sft:
            # MeanCut = inf: PyWGCNA's own choice is ignored; the power is chosen below with the
            # same rule as the R script.
            _, sft = WGCNA.pickSoftThreshold(dat_expr, RsquaredCut=RSQUARED_CUT, MeanCut=np.inf,
                                             powerVector=POWER_VECTOR, networkType=NETWORK_TYPE,
                                             blockSize=GENE_NUM)
        result.update(sft_elapsed=t_sft.elapsed, sft_cpu=t_sft.cpu_time)
        sft.to_csv(AUDIT_DIR / f"{PREFIX}.sft.csv", index=False)
        signed_r2 = -np.sign(sft["slope"].astype(float)) * sft["SFT.R.sq"].astype(float)
        ok = np.isfinite(signed_r2) & (signed_r2 > RSQUARED_CUT)
        if not ok.any():
            raise RuntimeError(f"No power reached signed R^2 > {RSQUARED_CUT}.")
        power = int(sft.loc[ok, "Power"].min())
        result["selected_power"] = power
        print(f"Selected power: {power}; soft-threshold elapsed: {t_sft.elapsed:.3f} s", flush=True)

        gc.collect()
        stage = "network"
        with Timer() as t_net:
            # Same steps as PyWGCNA WGCNA.findModules()
            adjacency = WGCNA.adjacency(dat_expr, power=power, adjacencyType=NETWORK_TYPE)
            tom = WGCNA.TOMsimilarity(adjacency, TOMType=TOM_TYPE, TOMDenom="min")
            del adjacency
            diss_tom = (1 - tom).round(decimals=8)
            del tom
            gene_tree = linkage(squareform(diss_tom.values, checks=False), method="average")
            dynamic_mods = WGCNA.cutreeHybrid(dendro=gene_tree, distM=diss_tom,
                                              cutHeight=DETECT_CUT_HEIGHT,
                                              minClusterSize=MIN_MODULE_SIZE,
                                              deepSplit=DEEP_SPLIT, pamStage=True,
                                              pamRespectsDendro=PAM_RESPECTS_DENDRO)
            del diss_tom
            dynamic_colors = pd.Series(WGCNA.labels2colors(labels=dynamic_mods), index=dat_expr.columns)
            if len(set(dynamic_colors) - {"grey"}) > 1:
                merged = WGCNA.mergeCloseModules(dat_expr, dynamic_colors, cutHeight=MERGE_CUT_HEIGHT)
                module_colors = pd.Series(np.asarray(merged["colors"]), index=dat_expr.columns)
            else:
                module_colors = dynamic_colors
            mes = WGCNA.moduleEigengenes(dat_expr, module_colors)["eigengenes"]
            mes = WGCNA.orderMEs(mes.drop(columns=["MEgrey"], errors="ignore"))
        result.update(network_elapsed=t_net.elapsed, network_cpu=t_net.cpu_time)
        sizes = module_colors.value_counts().sort_index()
        pd.DataFrame({"module": sizes.index, "genes": sizes.values}).to_csv(
            AUDIT_DIR / f"{PREFIX}.modules.csv", index=False)
        result["modules"] = int((sizes.index != "grey").sum())

        result["total_elapsed"] = t_pre.elapsed + t_sft.elapsed + t_net.elapsed
        result["status"] = "completed"
        print(f"Network elapsed: {t_net.elapsed:.3f} s; modules (non-grey): {result['modules']}")
        print(f"Total elapsed: {result['total_elapsed']:.3f} s")
        print("Benchmark completed successfully")
        write_result(result)
    except Exception as exc:
        result["status"] = f"failed_{stage}"
        result["error"] = f"{type(exc).__name__}: {exc}"
        write_result(result)
        raise


if __name__ == "__main__":
    main()
