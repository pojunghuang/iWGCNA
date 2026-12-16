#!/usr/bin/env python3
"""Builds Supplementary Table S1 (Excel) from the benchmark outputs.

Usage (from the repository root, after run/run_benchmark.sh):
  python3 scripts/make_table_s1.py [results_dir] [output_xlsx]
  defaults: results  results/Supplementary_Table_S1.xlsx
Requires: Python 3 with openpyxl (pip install openpyxl).

Sheets, in the order the manuscript cites them (layout and styles come from
scripts/templates/Supplementary_Table_S1_template.xlsx, whose sheets are renamed here):
  S1a  mean ± SD per software and gene-set size: total runtime, peak memory, speedup vs WGCNA
  S1b  every replicate: total runtime, peak memory (KiB and GiB)
  S1c  mean ± SD of each timed stage (preprocessing, soft threshold, network), selected power and
       number of modules, per software and gene-set size (built from the S1a layout)
  S1d  the ENCODE files used (data/sample_manifest.tsv)

Only runs that completed (status "completed", exit status 0) are used. Runtime is
total_elapsed from timings.csv (preprocessing + soft threshold + network; reading the input file
is not timed). Peak memory is peak_rss_kb from memory.csv (maximum resident set size, the value
GNU time %M reports, in KiB). SD is the sample standard deviation (n - 1).
"""
import csv
import re
import statistics
import sys
from pathlib import Path

import openpyxl
from copy import copy
from openpyxl.styles import Alignment, Border, Font, PatternFill

REPO = Path(__file__).resolve().parent.parent
TEMPLATE = REPO / "scripts" / "templates" / "Supplementary_Table_S1_template.xlsx"
MANIFEST = REPO / "data" / "sample_manifest.tsv"

# tool label -> name in the table, in table order
SOFTWARE = {"wgcna_refblas": "WGCNA", "pywgcna": "PyWGCNA", "iwgcna_openblas": "iWGCNA"}
REFERENCE = "WGCNA"
KB_PER_GIB = 1024 ** 2

results_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "results"
output = Path(sys.argv[2]) if len(sys.argv) > 2 else results_dir / "Supplementary_Table_S1.xlsx"


def read_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def load_runs():
    runs = []
    for tool, name in SOFTWARE.items():
        tdir = results_dir / tool
        if not (tdir / "timings.csv").exists():
            print(f"warning: no results for {tool} in {tdir}", file=sys.stderr)
            continue
        # keep the last attempt of each (genes, replicate)
        timings = {(int(r["requested_genes"]), int(r["replicate"])): r
                   for r in read_csv(tdir / "timings.csv")}
        memory = {(int(r["genes"]), int(r["replicate"])): r for r in read_csv(tdir / "memory.csv")}
        for key in sorted(timings):
            t, m = timings[key], memory.get(key)
            if t["status"] != "completed" or m is None or m["exit_status"] != "0":
                print(f"skipped (not completed): {tool} genes={key[0]} replicate={key[1]}",
                      file=sys.stderr)
                continue
            runs.append(dict(software=name, genes=key[0], replicate=key[1],
                             samples=int(t["samples"]), threads=int(t["threads"]),
                             runtime=float(t["total_elapsed"]), rss_kb=int(m["peak_rss_kb"]),
                             preprocess=float(t["preprocess_elapsed"]), sft=float(t["sft_elapsed"]),
                             network=float(t["network_elapsed"]), power=int(float(t["selected_power"])),
                             modules=int(t["modules"])))
    if not runs:
        sys.exit(f"No completed runs found in {results_dir}")
    order = list(SOFTWARE.values())
    runs.sort(key=lambda r: (order.index(r["software"]), r["genes"], r["replicate"]))
    return runs


def distinct(values):
    return "/".join(str(v) for v in sorted(set(values)))


def build_s1c(wb, groups, reps, samples_txt, threads_txt, cpu, ram):
    """S1c: a copy of the S1a sheet (same styles) with stage-level columns."""
    ws = wb.copy_worksheet(wb["Supplementary Table S1a"])
    ws.title = "Supplementary Table S1c"
    ncol = 9
    # one more column than S1a: copy the styles and width of column H into column I
    for r in range(1, ws.max_row + 1):
        src, dst = ws.cell(r, 8), ws.cell(r, 9)
        if src.has_style:
            dst._style = copy(src._style)
    for col, width in zip("ABCDEFGHI", (18, 12, 10, 22, 24, 30, 22, 14, 12)):
        ws.column_dimensions[col].width = width
    for rng in list(ws.merged_cells.ranges):
        ws.unmerge_cells(str(rng))
        ws.merge_cells(start_row=rng.min_row, start_column=1, end_row=rng.max_row, end_column=ncol)
    ws["A1"] = "Supplementary Table S1c. Runtime of each analysis stage across gene-set sizes."
    ws["A2"] = (f"Values are presented as mean ± SD (seconds) from {len(reps)} independent runs using "
                f"{samples_txt} RNA-seq samples and {threads_txt} threads, on a {cpu} system with {ram} "
                f"RAM. The three stages add up to the total runtime in Supplementary Table S1a.")
    headers = ["Software", "Genes (n)", "Runs (n)", "Preprocessing (s), mean ± SD",
               "Soft-threshold selection (s), mean ± SD",
               "Network construction and module detection (s), mean ± SD",
               "Total runtime (s), mean ± SD", "Selected power", "Modules (n)"]
    for c, h in enumerate(headers, start=1):
        ws.cell(4, c).value = h
    rows = []
    for (software, genes), rs in groups.items():
        rows.append([software, genes, len(rs),
                     mean_sd([x["preprocess"] for x in rs], 2), mean_sd([x["sft"] for x in rs], 2),
                     mean_sd([x["network"] for x in rs], 2), mean_sd([x["runtime"] for x in rs], 2),
                     distinct(x["power"] for x in rs), distinct(x["modules"] for x in rs)])
    fill_rows(ws, 5, 28, ncol, rows)
    for r in range(5, 5 + len(rows)):   # power/modules are text when replicates differ ("12/14")
        for c in (8, 9):
            ws.cell(r, c).alignment = Alignment(horizontal="right")
            v = ws.cell(r, c).value
            if isinstance(v, str) and v.isdigit():
                ws.cell(r, c).value = int(v)
    ws["A30"] = ("Stage definitions: Preprocessing = removal of genes flagged by goodSamplesGenes "
                 "(zero or near-zero variance) and selection of the most variable genes (reading the "
                 "input file is not included). Soft-threshold selection = pickSoftThreshold over powers "
                 "1-10 and 12-30 (step 2), signed network; the selected power is the lowest with signed "
                 "R² > 0.85. Network construction and module detection = adjacency, topological overlap "
                 "matrix, average-linkage clustering, dynamic tree cut (minimum module size 30) and "
                 "merging of modules with eigengene dissimilarity < 0.25 (R: blockwiseModules, one "
                 "block; PyWGCNA: the same steps as findModules). Modules (n) excludes the unassigned "
                 "(grey) genes; R blockwiseModules also applies module-membership (kME) checks that "
                 "PyWGCNA does not, so module numbers can differ between R and PyWGCNA."
                 + variability_note(groups))
    ws.row_dimensions[30].height = 100 if not variability_note(groups) else 150
    ws.row_dimensions[4].height = 56


def variability_note(groups, cv_limit=0.25):
    """Explains groups whose total runtime varies by more than cv_limit (SD / mean)."""
    stages = (("preprocess", "preprocessing"), ("sft", "soft-threshold selection"),
              ("network", "network construction and module detection"))
    notes = []
    for (software, genes), rs in groups.items():
        rt = [x["runtime"] for x in rs]
        if len(rt) < 2 or statistics.stdev(rt) / statistics.mean(rt) <= cv_limit:
            continue
        slow = max(rs, key=lambda x: x["runtime"])
        others = sorted((x for x in rs if x is not slow), key=lambda x: x["replicate"])
        key, name = max(stages, key=lambda st: slow[st[0]] - statistics.mean(x[st[0]] for x in others))
        reps = " and ".join(str(x["replicate"]) for x in others)
        other_rt = " and ".join("%.2f" % x["runtime"] for x in others)
        other_stage = " and ".join("%.2f" % x[key] for x in others)
        notes.append(
            f"{software} at {genes:,} genes has a large SD because replicate {slow['replicate']} took "
            f"{slow['runtime']:.2f} s (replicates {reps}: "
            f"{other_rt} s); "
            f"the difference is in {name} ({slow[key]:.2f} s vs "
            f"{other_stage} s).")
    if not notes:
        return ""
    return (" Variability: " + " ".join(notes) + " Runs were executed one at a time with no other "
            "workload on the host.")


def mean_sd(values, digits):
    m = statistics.mean(values)
    sd = f"{statistics.stdev(values):.{digits}f}" if len(values) > 1 else "NA"
    return f"{m:.{digits}f} ± {sd}"


def hardware():
    """CPU and memory from the launcher's environment.txt (first one found)."""
    for tool in SOFTWARE:
        env = results_dir / tool / "environment.txt"
        if env.exists():
            text = env.read_text()
            model = re.search(r"Model name:\s*(.+)", text)
            sockets = re.search(r"Socket\(s\):\s*(\d+)", text)
            mem = re.search(r"MemTotal:\s*(\d+) kB", text)
            if model and sockets and mem:
                cpu = model.group(1).replace("(R)", "").replace(" CPU", "")
                cpu = re.sub(r"\s*@\s*([\d.]+)GHz", r" (\1 GHz)", cpu).strip()
                prefix = {1: "", 2: "dual "}.get(int(sockets.group(1)), f"{sockets.group(1)}-socket ")
                return f"{prefix}{cpu}", f"{int(mem.group(1)) // KB_PER_GIB} GiB"  # as free -g
    return "[hardware]", "[memory]"


def clear_row_style(ws, row, ncol):
    for c in range(1, ncol + 1):
        cell = ws.cell(row, c)
        cell.value = None
        cell.fill, cell.border, cell.font, cell.alignment = PatternFill(), Border(), Font(), Alignment()


def fill_rows(ws, first, last_template_row, ncol, rows):
    """Writes rows from `first`; cells keep the template's style. Unused template rows are cleared."""
    capacity = last_template_row - first + 1
    if len(rows) > capacity:
        sys.exit(f"{ws.title}: {len(rows)} rows do not fit the template ({capacity} rows)")
    for i, values in enumerate(rows):
        for c, value in enumerate(values, start=1):
            ws.cell(first + i, c).value = value
    for r in range(first + len(rows), last_template_row + 1):
        clear_row_style(ws, r, ncol)


def main():
    runs = load_runs()
    cpu, ram = hardware()
    samples = sorted({r["samples"] for r in runs})
    threads = sorted({r["threads"] for r in runs})
    reps = sorted({r["replicate"] for r in runs})
    samples_txt = "/".join(map(str, samples))
    threads_txt = "/".join(map(str, threads))
    wb = openpyxl.load_workbook(TEMPLATE)
    # the template's sheets are S3a-c of an earlier numbering; the ENCODE sheet becomes S1d
    for old, new in (("S3a", "S1a"), ("S3b", "S1b"), ("S3c", "S1d")):
        ws = wb["Supplementary Table " + old]
        ws.title = "Supplementary Table " + new
        ws["A1"] = ws["A1"].value.replace("Supplementary Table " + old, "Supplementary Table " + new)

    # ---- S1a: summary ----------------------------------------------------------------
    groups = {}
    for r in runs:
        groups.setdefault((r["software"], r["genes"]), []).append(r)
    ref_mean = {g: statistics.mean(x["runtime"] for x in rs)
                for (s, g), rs in groups.items() if s == REFERENCE}
    rows = []
    for (software, genes), rs in groups.items():
        mean_rt = statistics.mean(x["runtime"] for x in rs)
        speedup = round(ref_mean[genes] / mean_rt, 2) if genes in ref_mean else None
        rows.append([software, genes, rs[0]["samples"], rs[0]["threads"], len(rs),
                     mean_sd([x["runtime"] for x in rs], 2),
                     mean_sd([x["rss_kb"] / KB_PER_GIB for x in rs], 3),
                     speedup])
    ws = wb["Supplementary Table S1a"]
    ws["A2"] = (f"Values are presented as mean ± SD from {len(reps)} independent runs using "
                f"{samples_txt} RNA-seq samples and {threads_txt} threads. Benchmarking was performed "
                f"on a {cpu} system with {ram} RAM. Peak memory usage is reported in GiB, and runtime "
                f"speedup was calculated relative to WGCNA.")
    fill_rows(ws, 5, 28, 8, rows)
    for r in range(5, 5 + len(rows)):   # speedups always with two decimals (1.10, not 1.1)
        ws.cell(r, 8).number_format = "0.00"
    ws["A30"] = ("Calculation notes: Runtime represents total elapsed time (preprocessing + "
                 "soft-threshold selection + network construction and module detection; reading the "
                 "input file is not included). Peak memory (GiB) = peak memory (KiB) / 1,048,576 "
                 "(maximum resident set size, measured inside the container). Speedup = mean WGCNA "
                 "runtime / mean software runtime at the same gene count. WGCNA: R WGCNA 1.74 with "
                 "reference BLAS/LAPACK (dockerpjhuang/iwgcna:refblas); iWGCNA: R WGCNA 1.74 with "
                 "OpenBLAS 0.3.31 (dockerpjhuang/iwgcna:openblas_py); PyWGCNA 2.2.1 with OpenBLAS "
                 "0.3.31 (dockerpjhuang/iwgcna:openblas_py)." + variability_note(groups))
    ws.row_dimensions[30].height = 62 if not variability_note(groups) else 110

    # ---- S1b: every replicate --------------------------------------------------------
    ws = wb["Supplementary Table S1b"]
    ws["A2"] = (f"{len(reps)} independent runs per software and gene-set size using {samples_txt} "
                f"RNA-seq samples and {threads_txt} threads. Benchmarking hardware: {cpu}, {ram} RAM. "
                f"Memory values are reported in KiB and GiB.")
    ws.cell(4, 7).value = "Peak memory (KiB; Max RSS)"
    fill_rows(ws, 5, 76, 8, [[r["software"], r["genes"], r["samples"], r["threads"], r["replicate"],
                              r["runtime"], r["rss_kb"], r["rss_kb"] / KB_PER_GIB] for r in runs])

    # ---- S1c: stage runtimes ----------------------------------------------------------
    build_s1c(wb, groups, reps, samples_txt, threads_txt, cpu, ram)

    # ---- S1d: ENCODE files ------------------------------------------------------------
    ws = wb["Supplementary Table S1d"]
    with open(MANIFEST, newline="") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    fill_rows(ws, 4, 103, 4, [[int(m["no"]), m["encode_accession"], m["file_name"], m["download_url"]]
                              for m in manifest])
    wb.move_sheet("Supplementary Table S1d", offset=len(wb.sheetnames) - 1 - wb.sheetnames.index("Supplementary Table S1d"))

    output.parent.mkdir(parents=True, exist_ok=True)
    wb.save(output)
    print(f"Wrote {output}: {len(runs)} runs, {len(groups)} software x gene-set rows")


if __name__ == "__main__":
    main()
