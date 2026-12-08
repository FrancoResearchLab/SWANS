FROM rocker/tidyverse:4.4.0
LABEL original_author="wafulae@chop.edu"
LABEL current_maintainer="beigelk@chop.edu"
LABEL version="1.4"
WORKDIR /rocker-build/
ENV DEBIAN_FRONTEND=noninteractive

# ---------- 1. System packages ----------
RUN apt-get update -qq && apt-get install -y --no-install-recommends \
    build-essential bzip2 curl jq libgmp3-dev libgdal-dev libudunits2-dev \
    libpoppler-cpp-dev libglpk-dev libncurses5 libssl-dev libncurses5-dev \
    libncursesw5-dev libreadline-dev libsqlite3-dev libgdbm-dev libdb5.3-dev \
    libbz2-dev libexpat1-dev liblzma-dev libfftw3-3 libfftw3-dev libffi-dev \
    libuuid1 gsl-bin libgsl-dev wget xorg zlib1g-dev sendmail sendmail-cf m4 \
    mailutils ca-certificates \
    && update-ca-certificates \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# ---------- 2. Python 3.11 ----------
RUN cd /usr/src && \
    wget --no-check-certificate https://www.python.org/ftp/python/3.11.9/Python-3.11.9.tgz && \
    file Python-3.11.9.tgz && ls -l Python-3.11.9.tgz

RUN cd /usr/src && tar xzf Python-3.11.9.tgz

RUN cd /usr/src/Python-3.11.9 && ./configure

RUN cd /usr/src/Python-3.11.9 && make -j"$(nproc)"

RUN cd /usr/src/Python-3.11.9 && make altinstall && \
    cd / && rm -rf /usr/src/Python-3.11.9* && \
    ln -sf /usr/local/bin/python3.11 /usr/local/bin/python3 && \
    ln -sf /usr/local/bin/python3.11 /usr/local/bin/python

RUN python3 -m pip install --upgrade pip \
    --trusted-host pypi.org --trusted-host files.pythonhosted.org

# ---------- 3. Python packages ----------
RUN python3 -m pip install --no-cache-dir \
    "matplotlib==3.7.1" "numpy==1.24.3" "pandas==2.0.1" \
    "scikit-learn==1.2.2" "scipy==1.10.1" "seaborn==0.12.2" \
    "multiqc==1.25" "setuptools==46.3.0" "snakemake==8.11.6" \
    "umap-learn==0.5.7" "utils==1.0.1" "wheel==0.34.2"

# ---------- 4. Persistent R options (each R -e is a fresh session) ----------
RUN echo 'options(timeout=9999999, Ncpus=max(1L, parallel::detectCores()-1L))' \
    >> /usr/local/lib/R/etc/Rprofile.site

# ---------- 5. BiocManager and base R packages ----------
RUN R -e "install.packages(c('optparse','BiocManager'), dependencies=TRUE)" && \
    R -e "BiocManager::install(version='3.20', ask=FALSE)"

RUN R -e "BiocManager::install('multtest', dependencies=TRUE)" && \
    R -e "install.packages(c('mutoss','metap'), dependencies=TRUE)"

# ---------- 6. Bioconductor / CRAN packages, in groups ----------
RUN R -e 'BiocManager::install(c( \
    "SingleCellExperiment","SummarizedExperiment","Biobase",\
    "GenomicRanges", "GenomeInfoDb","GenomicAlignments","IRanges","S4Vectors","BiocGenerics", \
    "MatrixGenerics","DelayedArray","DelayedMatrixStats","HDF5Array", \
    "batchelor","limma","DropletUtils","glmGamPoi"), \
    dependencies=TRUE)'

RUN R -e 'BiocManager::install(c( \
    "BSgenome.Hsapiens.UCSC.hg38","EnsDb.Hsapiens.v86","biomaRt", \
    "TFBSTools","DirichletMultinomial","fgsea","msigdbr"), \
    dependencies=TRUE)'

RUN R -e 'BiocManager::install(c( \
    "reshape2","RColorBrewer","progressr","ggrepel","data.table","future", \
    "clustree","ggraph","yaml","pdftools","rsconnect","lme4","DT","xfun","sp", \
    "terra","ggrastr","vroom","devtools","tidyverse","viridis","viridisLite", \
    "rcartocolor","gprofiler2","hdf5r","jsonlite","htmltools"), \
    dependencies=TRUE)'

RUN R -e 'BiocManager::install(c( \
    "harmony","SeuratObject","sctransform","Seurat","SoupX","NMF","SingleR"), \
    dependencies=TRUE)'

RUN R -e "install.packages('qs')" && \
    R -e "install.packages('qs2', repos='https://cran.r-project.org/', dependencies=TRUE)"

# ---------- 7. GitHub packages: one per layer, with token via build secret ----------
# matrixStats dev version (needed by MatrixGenerics; CRAN has 1.3.0)
RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('HenrikBengtsson/matrixStats', ref='develop')"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('immunogenomics/presto', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('cole-trapnell-lab/monocle3', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('chris-mcginnis-ucsf/DoubletFinder', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('satijalab/seurat-data', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('satijalab/azimuth', ref='master', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('satijalab/seurat-wrappers', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('jokergoo/circlize', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('jokergoo/ComplexHeatmap', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('jinworks/CellChat', dependencies=TRUE)"

RUN --mount=type=secret,id=github_pat \
    export GITHUB_PAT="$(cat /run/secrets/github_pat)" && \
    R -e "remotes::install_github('10XGenomics/loupeR', dependencies=TRUE)"

ENV DEBIAN_FRONTEND=
WORKDIR /home/rstudio
