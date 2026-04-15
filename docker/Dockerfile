FROM condaforge/mambaforge:latest

LABEL maintainer="Ken Chen <chenkenbio@gmail.com>"
LABEL description="eCLIP/seCLIP processing pipeline with skipper peak calling"

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    wget \
    curl \
    git \
    && rm -rf /var/lib/apt/lists/*

# Create conda environment
COPY environment.yaml /tmp/environment.yaml
RUN mamba env create -f /tmp/environment.yaml && mamba clean -afy

ENV PATH="/opt/conda/envs/eclip/bin:$PATH"
ENV CONDA_DEFAULT_ENV=eclip

# Install macs-rna for strand-specific peak calling
RUN pip install --no-cache-dir git+https://github.com/chenkenbio/macs-rna.git

# Clone skipper for R/Python peak calling scripts
RUN git clone --depth 1 https://github.com/YeoLab/skipper.git /opt/skipper

# Preserve local skipper fixes without vendoring the whole checkout.
COPY patches/skipper-local.patch /tmp/skipper-local.patch
RUN git -C /opt/skipper apply /tmp/skipper-local.patch

# Copy pipeline
COPY Snakefile /opt/eclip/Snakefile
COPY scripts/ /opt/eclip/scripts/

WORKDIR /data

ENTRYPOINT ["bash", "-c"]
CMD ["snakemake --help"]
