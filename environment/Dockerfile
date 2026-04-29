# hash:sha256:0efcd0654b6efc148d53ee03b3fcc795fa395e4f0d814d89d835c762c0b02e8a
ARG REGISTRY_HOST
FROM $REGISTRY_HOST/codeocean/bioconductor-320:RELEASE_3_20_NoGPU

ARG DEBIAN_FRONTEND=noninteractive
ARG GIT_ASKPASS
COPY git-ask-pass /

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        bcftools=1.19-1build2 \
        libbz2-dev=1.0.8-5.1build0.1 \
        liblzma-dev=5.6.1+really5.4.5-1ubuntu0.2 \
        openjdk-17-jre-headless=17.0.18+8-1~24.04.1 \
        samtools=1.19.2-1build2 \
        tabix=1.19+ds-1.1build3 \
        zlib1g-dev=1:1.3.dfsg-3.1ubuntu2.1 \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript -e 'remotes::install_version("arrow", "23.0.1.2")' \
    && Rscript -e 'remotes::install_version("dplyr", "1.2.1")' \
    && Rscript -e 'remotes::install_version("digest", "0.6.39")' \
    && Rscript -e 'remotes::install_version("jsonlite", "2.0.0")' \
    && Rscript -e 'remotes::install_version("remotes", "2.5.0")'

RUN Rscript -e 'options(warn=2); BiocManager::install(c( \
        "DelayedArray", \
        "SummarizedExperiment", \
        "VariantAnnotation" \
    ))' # Original versions: 0.36.1 1.40.0 1.56.0
