# syntax=docker/dockerfile:1
#
# dockerpjhuang/iwgcna : iWGCNA Shiny web application
#
#   - Environment: dockerpjhuang/iwgcna:openblas_py
#     (R 4.5.2 + OpenBLAS 0.3.31 + 375 pinned R packages + PyWGCNA 2.2.1)
#   - App source and bundled data: ./iWGCNA  ->  /root/iWGCNA
#   - Shiny listens on 0.0.0.0:3838 (Rprofile.site)
#
# Build (from this folder):
#   docker build -t dockerpjhuang/iwgcna .
# Run:
#   docker run --rm -p 3838:3838 dockerpjhuang/iwgcna      # then open http://localhost:3838

ARG BASE_IMAGE=dockerpjhuang/iwgcna:openblas_py
FROM ${BASE_IMAGE}

LABEL org.opencontainers.image.title="iWGCNA Shiny application" \
      maintainer="Po Jung Huang <pjhuang@gap.cgu.edu.tw>"

# App source, demo data, STRING and DAVID annotation files
COPY iWGCNA/ /root/iWGCNA/

# Data/ is where the app writes each analysis session (relative path in Server/2_preprocessing.R)
RUN mkdir -p /root/iWGCNA/Data && rm -f /root/iWGCNA/Data/.gitkeep

# Shiny listens on 0.0.0.0:3838
COPY Rprofile.site /usr/lib/R/etc/

EXPOSE 3838

CMD ["R", "-e", "shiny::runApp('/root/iWGCNA')"]
