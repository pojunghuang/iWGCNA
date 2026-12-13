# syntax=docker/dockerfile:1
#
# dockerpjhuang/iwgcna:openblas + PyWGCNA 2.2.1 (https://github.com/mortazavilab/PyWGCNA)
#
#   - Everything from dockerpjhuang/iwgcna:openblas (../r_env/Dockerfile.openblas) (R 4.5.2, OpenBLAS 0.3.31, 372+3 R packages)
#   - Python 3.13 with Debian's numpy/scipy/pandas/scikit-learn/statsmodels/matplotlib/seaborn,
#     which link to the system OpenBLAS 0.3.31 (the same library R uses)
#   - PyWGCNA and the remaining dependencies in the venv /opt/pywgcna, pinned in requirements.lock
#
# PyWGCNA 2.2.1 does not cap its dependency versions and breaks with pandas >= 3 and numpy 2.5,
# so every version is pinned here.
#
# Build:   docker build -t dockerpjhuang/iwgcna:openblas_py .
# Use:     docker run --rm -it dockerpjhuang/iwgcna:openblas_py python     (python = /opt/pywgcna/bin/python)
# Check:   docker run --rm dockerpjhuang/iwgcna:openblas_py python /opt/pywgcna-check/verify_pywgcna.py

ARG BASE_IMAGE=dockerpjhuang/iwgcna:openblas
FROM ${BASE_IMAGE}

LABEL org.opencontainers.image.title="iWGCNA base environment (R 4.5.2 + OpenBLAS 0.3.31 + PyWGCNA 2.2.1)"

# ---------------------------------------------------------------------------
# 1. Python scientific stack from Debian (apt sources are pinned to snapshot
#    20260331T000000Z by the base image). Versions are spelled out so the build
#    fails instead of drifting if the snapshot ever serves something else.
# ---------------------------------------------------------------------------
RUN apt-get update \
 && apt-get -o Acquire::Retries=10 install -y --no-install-recommends \
      python3-venv=3.13.9-3 \
      python3-pip=26.0.1+dfsg-1 \
      python3-numpy=1:2.3.5+ds-3 \
      python3-scipy=1.16.3-4 \
      python3-pandas=2.3.3+dfsg-3 \
      python3-sklearn=1.8.0+dfsg-3 \
      python3-statsmodels=0.14.6+dfsg-1 \
      python3-matplotlib=3.10.7+dfsg1-3 \
      python3-seaborn=0.13.2-6 \
      python3-networkx=3.4.2-4 \
      python3-requests=2.32.5+dfsg-1 \
      python3-psutil=7.1.0-1 \
 && rm -rf /var/lib/apt/lists/*

# ---------------------------------------------------------------------------
# 2. PyWGCNA in a venv that also sees the Debian packages above
# ---------------------------------------------------------------------------
COPY requirements.lock /opt/pywgcna-check/requirements.lock
RUN python3 -m venv --system-site-packages /opt/pywgcna \
 && /opt/pywgcna/bin/pip install --no-cache-dir --no-deps -r /opt/pywgcna-check/requirements.lock \
 && /opt/pywgcna/bin/pip check

ENV PATH=/opt/pywgcna/bin:$PATH \
    MPLBACKEND=Agg

# ---------------------------------------------------------------------------
# 3. Verify: versions, BLAS linkage, a small end-to-end PyWGCNA run, and R
# ---------------------------------------------------------------------------
COPY verify_pywgcna.py /opt/pywgcna-check/verify_pywgcna.py
RUN python /opt/pywgcna-check/verify_pywgcna.py \
 && Rscript /opt/iwgcna/verify_env.R

CMD ["bash"]
