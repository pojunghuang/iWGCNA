# iWGCNA multi-species functional enrichment validation

This repository tests whether the functional enrichment step of **iWGCNA** works across species. Gene lists from 13 organisms (mammals, a fish, an insect, a nematode, plants and protists) are mapped to **STRING v12.5** and tested for GO and KEGG enrichment.

This folder of the [iWGCNA repository](../README.md) contains the input data, the analysis code, the container reference and the expected outputs for the cross-species validation reported in the iWGCNA Technical Note submitted to *GigaScience*. The analysis runs in the same Docker image used for the iWGCNA benchmark, `dockerpjhuang/iwgcna:openblas_py`, which is also the base of the iWGCNA web application image.

## Folder structure

```
functional_enrichment/
├── run/
│   └── run_functional_enrichment.sh  # Entry point: runs the analysis in Docker
├── scripts/
│   ├── species_validation.R          # Identifier mapping, GO/KEGG enrichment, summary
│   └── compare_results.R             # Compares a new run with expected_results/
├── data/
│   ├── species_metadata.tsv          # Species, NCBI Taxonomy ID, organism group
│   ├── gene_lists/                   # Input gene lists, one per species (<Genus_species>.txt)
│   └── SHA256SUMS                    # Checksums of the input files
└── expected_results/                 # Outputs of the run reported in the manuscript
```

## Species

| Species | NCBI Taxonomy ID | Group | Identifier type (example) |
|---|---|---|---|
| *Arabidopsis thaliana* | 3702 | Plant | AGI locus (AT1G01030) |
| *Bos taurus* | 9913 | Mammal | Gene symbol (USP18) |
| *Caenorhabditis elegans* | 6239 | Nematode | Gene name (unc-17) |
| *Danio rerio* | 7955 | Fish | Ensembl gene (ENSDARG00000000001) |
| *Drosophila melanogaster* | 7227 | Insect | NCBI Gene ID (31016) |
| *Glycine max* | 3847 | Plant | Locus tag (GLYMA_01G001600) |
| *Mus musculus* | 10090 | Mammal | Gene symbol (Iigp1) |
| *Oryza sativa* | 39947 | Plant | RAP-DB locus (Os01g0102600) |
| *Plasmodium falciparum* | 36329 | Protist | Locus tag (PF3D7_0312300) |
| *Rattus norvegicus* | 10116 | Mammal | Gene symbol (Fbl) |
| *Sus scrofa* | 9823 | Mammal | Mixed: Ensembl / symbol / StringTie (MSTRG.*) |
| *Trichomonas vaginalis* | 5722 | Protist | Locus tag (TVAG_054130) |
| *Zea mays* | 4577 | Plant | B73 gene ID (ZEAMMB73_Zm00001d053438) |

## Requirements

- Linux (x86_64) with Docker (tested with Docker Engine 29.5.2).
- Internet access to STRING: the identifier files are downloaded from `stringdb-downloads.org`, and the enrichment is computed by the STRING v12.5 API (`https://version-12-5.string-db.org`).
- No R installation is needed on the host. A full run takes about 4 minutes and downloads about 75 MB.

### Container

| Component | Version |
|---|---|
| Image | `dockerpjhuang/iwgcna:openblas_py` |
| Image digest | `sha256:3478340767d52cdc56a471e8a12c5f46c0959730bb0edd9c74e73dc2e827ded7` |
| R | 4.5.2 (Debian snapshot 2026-03-31) |
| Bioconductor | 3.22 |
| STRINGdb | 2.22.0 |
| dplyr | 1.2.0 |
| readr | 2.2.0 |
| BLAS/LAPACK | OpenBLAS 0.3.31 (not used by this analysis) |

The Dockerfiles and lock files for the image are in [`../r_env`](../r_env) and [`../openblas_py`](../openblas_py). To pull a fixed version:

```bash
docker pull dockerpjhuang/iwgcna:openblas_py
docker run --rm dockerpjhuang/iwgcna:openblas_py Rscript -e 'sessionInfo(); packageVersion("STRINGdb")'
```

## Usage

```bash
git clone https://github.com/pojunghuang/iWGCNA.git
cd iWGCNA/functional_enrichment
bash run/run_functional_enrichment.sh
```

The script checks the input checksums, pulls the image if needed, runs the analysis as the current user and writes everything to `results/`. Set `IMAGE` to use another image tag or digest, and `RESULTS_DIR` to write elsewhere.

To compare your run with the published one:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD:/workspace" -w /workspace \
    dockerpjhuang/iwgcna:openblas_py Rscript scripts/compare_results.R results expected_results
```

This compares, for every species, the identifier counts, mapping rate, number of significant terms and the sets of significant GO and KEGG terms. It writes `results/comparison.tsv` and exits with status 1 if anything differs.

## Method

The parameters are the ones used by the iWGCNA web application (`iWGCNA/Server/clustergvis_function.R`). For each species in `data/species_metadata.tsv`, `scripts/species_validation.R` does the following:

1. Reads the gene list, trims whitespace, and removes empty and duplicate identifiers.
2. Maps the identifiers to STRING protein IDs with STRINGdb (STRING v12.5, `score_threshold = 400`, species given by its NCBI Taxonomy ID).
3. Runs enrichment for GO Biological Process, Molecular Function and Cellular Component, and for KEGG pathways, with the mapped STRING proteins as input and the whole genome as background (STRINGdb `get_enrichment()`).
4. Keeps the terms with FDR < 0.05 (Benjamini–Hochberg, as reported by STRING).
5. Writes the per-species results, the unmapped identifiers and a summary table.

Mapping rate (%) = unique mapped identifiers / unique input identifiers × 100.

## Outputs

| File | Description |
|---|---|
| `<species>_GO.tsv` | Significant GO terms (BP, MF and CC together; see the `category` column) |
| `<species>_KEGG.tsv` | Significant KEGG pathways |
| `species_validation_summary.tsv` | One row per species: taxonomy ID, group, input and mapped identifiers, mapping rate, STRING proteins, significant GO terms (per category and total), significant KEGG pathways, status |
| `unmapped/<species>.txt` | Input identifiers that could not be mapped to STRING |
| `run_info.tsv` | STRING version and API URL, thresholds, STRINGdb and R versions, time of the run |
| `string_files.sha256` | SHA-256 of the STRING identifier files used for mapping |
| `session_info.txt` | R `sessionInfo()` inside the container |
| `environment.txt` | Image name, ID and digest, Docker version, host |
| `validation.log` | Console log |

`results/string_cache/` holds the downloaded STRING files (about 75 MB). It is not part of `expected_results/`.

The columns of the GO and KEGG files are those returned by STRINGdb `get_enrichment()`: `category`, `term`, `number_of_genes`, `number_of_genes_in_background`, `ncbiTaxonId`, `inputGenes`, `preferredNames`, `p_value`, `fdr` and `description`. Rows are sorted by category, FDR and term.

## Results summary

| Species | Input | Mapped | Mapping rate (%) | GO BP | GO MF | GO CC | GO total | KEGG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| *A. thaliana* | 1,455 | 1,394 | 95.81 | 61 | 18 | 43 | 122 | 16 |
| *B. taurus* | 63 | 59 | 93.65 | 75 | 11 | 3 | 89 | 12 |
| *C. elegans* | 35 | 35 | 100.00 | 12 | 11 | 14 | 37 | 0 |
| *D. rerio* | 2,787 | 2,645 | 94.90 | 9 | 5 | 10 | 24 | 0 |
| *D. melanogaster* | 125 | 125 | 100.00 | 110 | 29 | 23 | 162 | 2 |
| *G. max* | 1,289 | 1,233 | 95.66 | 139 | 70 | 87 | 296 | 14 |
| *M. musculus* | 45 | 43 | 95.56 | 108 | 23 | 14 | 145 | 9 |
| *O. sativa* | 115 | 115 | 100.00 | 10 | 4 | 30 | 44 | 5 |
| *P. falciparum* | 690 | 633 | 91.74 | 0 | 0 | 0 | 0 | 0 |
| *R. norvegicus* | 244 | 239 | 97.95 | 66 | 21 | 49 | 136 | 6 |
| *S. scrofa* | 189 | 142 | 75.13 | 20 | 1 | 2 | 23 | 2 |
| *T. vaginalis* | 50 | 50 | 100.00 | 16 | 9 | 11 | 36 | 1 |
| *Z. mays* | 1,045 | 946 | 90.53 | 71 | 34 | 5 | 110 | 4 |
| **Total** | **8,132** | **7,659** | **94.18** | **697** | **236** | **291** | **1,224** | **71** |

Identifiers from all 13 species were mapped, and every species except *P. falciparum* had significant terms. When a species has no significant terms, the cause is the input list and the available annotation; the species is still supported. The lower mapping rate for *S. scrofa* comes mostly from novel StringTie transcripts (25 of the 47 unmapped identifiers are MSTRG.*), which have no reference protein; the full list is in `expected_results/unmapped/Sus_scrofa.txt`.

## Reproducibility

- The inputs are fixed by `data/SHA256SUMS`, and the software by the image digest above.
- The STRING identifier files used for mapping are recorded in `expected_results/string_files.sha256`.
- The enrichment itself is computed by the STRING v12.5 web API, so results depend on that versioned API remaining available. A rerun on 2026-12-13 with this image gave the same significant terms, p-values, FDR values and gene lists for every species as the original run made with R 4.5.1 and STRINGdb 2.20.0.

## Citation

If you use this repository, please cite the iWGCNA paper [FILL IN: journal, year, DOI] and see [`CITATION.cff`](../CITATION.cff).

**Authors:** Mu-Yun Xu†, Sin-Hong Shih†, Ching-Hsuan Lin, Pei-Yun Chen, Yi-Chun Chen, Cheng-Chi Yang, Chi-Ching Lee, Yuan-Ming Yeh, Wei-Hung Cheng\*, Po-Jung Huang\*

† These authors contributed equally. \* Corresponding authors.

## License

This project is licensed under the MIT License. See [`LICENSE`](../LICENSE).
