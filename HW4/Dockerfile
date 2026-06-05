# =============================
# Base image
# =============================
FROM continuumio/miniconda3:latest

# Avoid interactive prompts
ENV DEBIAN_FRONTEND=noninteractive

# =============================
# System dependencies
# =============================
RUN apt-get update && apt-get install -y \
    wget \
    git \
    build-essential \
    && rm -rf /var/lib/apt/lists/*

# =============================
# Copy conda environment
# =============================
COPY envs/pipeline_env.yml /tmp/pipeline_env.yml

# =============================
# Create conda environment
# =============================
RUN conda env create -f /tmp/pipeline_env.yml && \
    conda clean -a -y

# =============================
# Activate environment by default
# =============================
ENV PATH /opt/conda/envs/nf-pipeline/bin:$PATH

# =============================
# Set working directory
# =============================
WORKDIR /workspace

# =============================
# Default command
# =============================
CMD ["bash"]
