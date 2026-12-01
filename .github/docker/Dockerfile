# syntax=docker/dockerfile:1
# =========================================================================== *
# pulseR simulation image. Built by .github/workflows/sim-image.yml (context = repo root).
# Contains R, pinned CRAN binaries (incl. salso, no Rust needed), and pulseR
# installed from the exact commit. The harness is NOT baked in: it is
# bind-mounted at run time, so harness fixes need no rebuild.
# =========================================================================== *
ARG R_VERSION=4.6.2
FROM rocker/r-ver:${R_VERSION}

# CRAN snapshot date -> fixed package versions (P3M Linux binaries).
ARG CRAN_DATE=2026-11-10
ARG PULSER_COMMIT=unknown

ENV LANG=en_US.UTF-8 TZ=UTC \
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PULSER_COMMIT=${PULSER_COMMIT}

# Runtime + build libs for sf/units/igraph.
RUN apt-get update && apt-get install -y --no-install-recommends \
        libgdal-dev libgeos-dev libproj-dev libudunits2-dev libsqlite3-dev \
        libglpk-dev libxml2-dev libssl-dev git \
    && rm -rf /var/lib/apt/lists/*

# Point CRAN at a dated P3M snapshot for this Ubuntu release.
RUN . /etc/os-release && \
    echo "options(repos = c(CRAN = 'https://packagemanager.posit.co/cran/__linux__/${VERSION_CODENAME}/${CRAN_DATE}'))" \
      >> "${R_HOME}/etc/Rprofile.site"

RUN Rscript -e 'pk <- c("cluster","igraph","Matrix","mclust","salso","sf","spdep","units", \
                        "RANN","ClustGeo","remotes"); \
                install.packages(pk, Ncpus = 4); \
                miss <- pk[!vapply(pk, requireNamespace, NA, quietly = TRUE)]; \
                if (length(miss)) stop("failed: ", paste(miss, collapse = ", "))'

# pulseR from the build context (the repo at PULSER_COMMIT).
COPY . /tmp/pulseR
RUN R CMD INSTALL --no-docs --no-multiarch /tmp/pulseR && rm -rf /tmp/pulseR && \
    Rscript -e 'library(pulseR); \
      v <- sapply(c("pulseR","salso","igraph","mclust","sf","spdep"), \
                  function(p) as.character(packageVersion(p))); \
      v <- c(R = R.version.string, v, pulseR_commit = Sys.getenv("PULSER_COMMIT")); \
      writeLines(paste(names(v), v, sep = "\t"), "/opt/versions.txt"); print(v)'

LABEL org.opencontainers.image.title="pulseR-sim" \
      org.opencontainers.image.revision="${PULSER_COMMIT}"
CMD ["R"]
