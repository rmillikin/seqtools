# Use a base image that contains R
FROM rocker/r-ver:4.4.1

RUN apt-get update && apt-get install -y \
    libxml2-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libz-dev \
    libglpk-dev \
    libmagick++-dev
#     imagemagick
#FROM stewartlab/deseq2:v1
# libglpk-dev: igraph (an rrvgo dependency, added below) dyn.loads
# libglpk.so at runtime and fails without it, even though it isn't an
# R-level dependency install.packages() would catch.
# libmagick++-dev: same story for the magick package, a transitive
# dependency of GSVA's SpatialExperiment -- pre-existing, unrelated to the
# rrvgo work below, but the verification step added here now surfaces it
# (previously GSVA/SpatialExperiment silently failed to install with no
# hard build failure).

# Install BiocManager and DESeq2
RUN R -e "install.packages(c('BiocManager', 'optparse'), repos='https://cloud.r-project.org')"
# GSVABase isn't a real Bioconductor package (doesn't exist for this
# Bioconductor version) -- pre-existing typo that silently failed to
# install every time, since install.packages()/BiocManager::install()
# don't fail the build on their own. Dropped rather than fixed-to-match,
# since there's nothing to match: no such package exists to install.
RUN R -e "BiocManager::install(c('DESeq2', 'AnnotationDbi', 'org.Hs.eg.db', 'gprofiler2', 'GSVA', 'limma'))"

# Packages needed by src/gprofiler.r's rrvgo GO-term reduction (added
# 2026-07-24, "Fix rrvgo bugs in gprofiler.r..."): the two BiocManager::
# install calls above predate that commit and were never updated for it, so
# the script would fail immediately on `library(rrvgo)` without these.
# org.Dr.eg.db/org.Ss.eg.db must stay in sync with
# src/organism_orgdb_map.txt -- add both a package here and a mapping row
# there when supporting a new organism. Mirrors scRNAseq_downstream's
# Dockerfile, which needed the identical set of additions for the same
# rrvgo work.
RUN R -e "install.packages(c('dplyr', 'ggplot2', 'reshape2', 'devEMF', 'ggrepel', 'tidyr', 'tibble', 'jsonlite'), repos='https://cloud.r-project.org')"
RUN R -e "BiocManager::install(c('rrvgo', 'GO.db', 'org.Dr.eg.db', 'org.Ss.eg.db'), update = FALSE, ask = FALSE)"

# install.packages()/BiocManager::install() don't fail the build on a
# package install error -- they just warn and leave the package missing --
# so verify explicitly and fail the build hard if anything didn't actually
# install.
RUN R -e "\
pkgs <- c('DESeq2', 'AnnotationDbi', 'org.Hs.eg.db', 'gprofiler2', 'GSVA', 'limma', \
          'dplyr', 'ggplot2', 'reshape2', 'devEMF', 'ggrepel', 'tidyr', 'tibble', 'jsonlite', \
          'rrvgo', 'GO.db', 'org.Dr.eg.db', 'org.Ss.eg.db'); \
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]; \
if (length(missing) > 0) stop('Missing required packages: ', paste(missing, collapse = ', '))"
RUN R -e "BiocManager::install(c('DESeq2', 'AnnotationDbi', 'org.Hs.eg.db', 'gprofiler2', 'GSVA', 'GSEABase', 'limma', 'apeglm'))"
RUN R -e "install.packages('ashr', repos='https://cloud.r-project.org')"

# Copy the data from ./src to /src in the image
RUN rm -rf ./src/
COPY ./src /src
RUN chmod +x src/*
# Set the entrypoint to run the R script using Rscript
# #["Rscript", "/src/deseq2.r"]
ENTRYPOINT ["Rscript", "/src/deseq2.r"]
#CMD ["R"]