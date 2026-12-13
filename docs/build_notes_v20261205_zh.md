# iWGCNA images: reference BLAS / OpenBLAS（對應 iwgcna:v20261205）

## 產出的 images

| Image | 內容 | BLAS / LAPACK |
|---|---|---|
| `iwgcna/base_refblas:v20261205` | R 環境（無 app） | Reference BLAS/LAPACK 3.12.1（netlib，預設 BLAS） |
| `iwgcna/base_openblas:v20261205` | R 環境（無 app） | OpenBLAS 0.3.31（pthread） |
| `iwgcna:v20261205-refblas` | base_refblas + iWGCNA app | 同上 |
| `iwgcna:v20261205-openblas` | base_openblas + iWGCNA app | 同上 |
| `iwgcna/base_openblas_py:v20261205` | base_openblas + PyWGCNA 2.2.1（Python 3.13） | OpenBLAS 0.3.31（R 與 numpy 共用） |

原始 `iwgcna:v20261205`：R 4.5.2、Bioconductor 3.22、OpenBLAS **0.3.30**（pthread）。
它的 base 是互動安裝後 `docker commit` 產生的，沒有 Dockerfile。

## 檔案

```
build.sh                       一次建立 4 個 images：./build.sh [TAG] [APP_DIR]
base_refblas/                  reference BLAS 的 base image（Dockerfile、renv.lock、local_pkgs、verify_env.R）
base_openblas/                 OpenBLAS 的 base image（同上，只有 BLAS 不同）
base_openblas_py/              base_openblas + PyWGCNA（Dockerfile、requirements.lock、verify_pywgcna.py）
app/Dockerfile                 把 iWGCNA app 放進 base image（ARG BASE_IMAGE）
app/Rprofile.site              shiny.port=3838, host=0.0.0.0
used_packages.csv              app 程式碼用到的 R 套件與版本比對
v20261205_installed_packages.csv  iwgcna:v20261205 內所有已安裝套件
```

## 重建

```bash
./build.sh v20261205 /home/pjhuang/shinyproxy_iWGCNA/iWGCNA
```

或單獨建立：

```bash
docker build -t iwgcna/base_openblas:v20261205 base_openblas
docker build --build-arg BASE_IMAGE=iwgcna/base_openblas:v20261205 \
  --build-context app=/home/pjhuang/shinyproxy_iWGCNA/iWGCNA \
  -t iwgcna:v20261205-openblas app
```

R 套件全部從 source 編譯，每個 base 約 1–1.5 小時（16 jobs）。
可重現性的固定方式：
- base image：`r-base:4.5.2` 以 digest 固定
- 系統套件：snapshot.debian.org `20260331T000000Z`（OpenBLAS 因此固定為 0.3.31+ds-3）
- R 套件：`renv.lock`（CRAN、Bioconductor 3.22、GitHub commit SHA）
- 無公開來源的套件：`local_pkgs/`（ClusterGVis 0.1.4、KEGG.db 1.0、org.Tvaginalis.eg.db 0.1）

## 驗證結果（2026-12-09）

| 項目 | v20261205 | -refblas | -openblas |
|---|---|---|---|
| R | 4.5.2 | 4.5.2 | 4.5.2 |
| BLAS | OpenBLAS 0.3.30 | libblas 3.12.1 | OpenBLAS 0.3.31 |
| 391 個套件版本與 v20261205 不同的數量 | – | 0 | 0 |
| app 用到的 43 個套件可載入 | 43 | 43 | 43 |
| `pickSoftThreshold`（200×2000）SFT.R.sq | 0.0357 / 0.2453 / 0.6768 | 相同 | 相同 |
| Shiny app 啟動（HTTP 200） | – | OK | OK |

說明：
- 重建的 image 裡 `Matrix`、`nlme`、`rpart` 在 `/usr/lib/R/library` 留有 r-base 原本的舊版，
  但 `/usr/local/lib/R/site-library` 的新版（1.7-5、3.1-169、4.1.27）會先被載入，與 v20261205 相同。
- 重建的 image 載入 SummarizedExperiment 時多一行
  `replacing previous import 'S4Arrays::makeNindexFromArrayViewport'` 警告，不影響功能。
- 原 image 另外有 docopt/littler（r-base 的 apt 套件），重建版也有。

## App 用到的 R 套件（解析 iWGCNA/ 下所有 .R 檔，不含註解）

CRAN：bs4Dash 2.3.5、circlize 0.4.17、conflicted 1.2.0、dplyr 1.2.0、DT 0.34.0、fastDummies 1.7.5、
ggdendro 0.2.0、ggplot2 4.0.2、ggprism 1.0.7、ggraph 2.2.2、ggrepel 0.9.8、htmltools 0.5.9、igraph 2.2.2、
patchwork 1.3.2、plotly 4.12.0、purrr 1.2.1、reactable 0.4.5、readr 2.2.0、scales 1.4.0、shiny 1.13.0、
shinyalert 3.1.0、shinyjs 2.1.1、shinyscreenshot 0.2.1、shinyWidgets 0.9.1、tibble 3.3.1、tidygraph 1.3.1、
waiter 0.2.5.1、WGCNA 1.74

Bioconductor 3.22：Biobase 2.70.0、clusterProfiler 4.18.4、ComplexHeatmap 2.26.1、DESeq2 1.50.2、
GEOquery 2.78.0、limma 3.66.0、STRINGdb 2.22.0

GitHub：summaryBox 0.1.0（deepanshu88/summaryBox）
本地 tarball：ClusterGVis 0.1.4

R base：base、grDevices、grid、stats、tools、utils

另外 clusterProfiler / ClusterGVis 透過 OrgDb 使用 org.*.eg.db（Hs、Mm、Rn、Dr、Dm、Ce、At、Sc、Pf）、
GO.db、KEGG.db、org.Tvaginalis.eg.db，都已安裝且版本一致。

## WGCNA 速度比較（2026-12-09）

資料：Demo/GSE15459（192 樣本），取變異最大的 5000 / 10000 個基因；
`enableWGCNAThreads(20)`（同 app.R）、power 1:10,12..30、blockwiseModules（power 6, unsigned, minModuleSize 30, mergeCutHeight 0.25, 單一 block）。
主機 24 核心，三個 image 依序執行，各重複 2 次取平均（秒）。腳本：`benchmark/bench.R`，原始數據：`benchmark/results.csv`。

| 步驟 | 基因數 | v20261205（OpenBLAS 0.3.30） | -openblas（0.3.31） | -refblas（reference） | refblas / openblas |
|---|---|---|---|---|---|
| crossprod 3000×3000 | – | 0.21 | 0.23 | 14.1 | ~61× 慢 |
| pickSoftThreshold | 5000 | 2.5 | 2.9 | 2.3 | ~相同 |
| pickSoftThreshold | 10000 | 4.7 | 4.9 | 5.6 | ~1.1× |
| TOMsimilarityFromExpr | 5000 | 2.4 | 2.4 | 60.2 | ~25× 慢 |
| TOMsimilarityFromExpr | 10000 | 9.8 | 10.3 | 464.1 | ~45× 慢 |
| blockwiseModules | 5000 | 12.3 | 13.3 | 75.4 | ~5.7× 慢 |
| blockwiseModules | 10000 | 36.9 | 37.3 | 492.5 | ~13× 慢 |

- 三個 image 的結果完全相同（模組數 16 / 32，SFT.R.sq 總和一致）。
- OpenBLAS 0.3.30 與 0.3.31 差異在誤差範圍內（1–5%）。
- pickSoftThreshold 主要用 WGCNA 自己的多執行緒相關係數，與 BLAS 關係小；
  TOM 計算（矩陣乘法）完全依賴 BLAS，reference BLAS 是單執行緒，基因數越多差距越大。

## PyWGCNA（iwgcna/base_openblas_py:v20261205）

- `FROM iwgcna/base_openblas:v20261205`，R 環境完全不變（verify_env.R 375 個套件一致）。
- numpy 2.3.5、scipy 1.16.3、pandas 2.3.3、scikit-learn 1.8.0、statsmodels 0.14.6、matplotlib 3.10.7、seaborn 0.13.2
  來自 Debian（snapshot 20260331），numpy 連結系統 OpenBLAS 0.3.31（與 R 同一個）。
- PyWGCNA 2.2.1 與其餘相依套件裝在 venv `/opt/pywgcna`（已放進 PATH，`python` 即此 venv），
  版本全部固定於 `base_openblas_py/requirements.lock`，用 `--no-deps` 安裝後跑 `pip check`。
- 為什麼要固定版本：PyWGCNA 2.2.1 沒有限制相依套件上限，直接 `pip install` 會裝到 pandas 3.x
  （`TOMsimilarity` 出現 `assignment destination is read-only`）與 numpy 2.5（`cutreeHybrid` 出現 `IndexError`）而失敗。
- build 時會執行 `verify_pywgcna.py`（版本、BLAS、模擬資料跑完整 PyWGCNA 流程）與 R 的 `verify_env.R`。

使用：

```bash
docker run --rm -it iwgcna/base_openblas_py:v20261205 python
```

GSE15459 前 5000 個變異基因測試：power 5、8 個模組，`findModules` 約 52 秒（PyWGCNA 預設參數：
signed hybrid、minModuleSize 50；與 R WGCNA 的測試參數不同，時間不可直接比較）。
