# Build locally, then record the resulting image digest with the analysis.
# This image contains software and scripts, never sequencing data or references.
FROM mambaorg/micromamba:2.0.5@sha256:8d0d4cad074afe3ac93b58dce88bd2659153d3fa6de3a6968f501710e8d3c832

COPY --chown=$MAMBA_USER:$MAMBA_USER env/linux-64.explicit.txt /tmp/linux-64.explicit.txt
RUN micromamba create --yes --name mirna-fastq-counts --file /tmp/linux-64.explicit.txt \
    && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER scripts/ /opt/mirna-pipeline/scripts/
ENV PATH="/opt/conda/envs/mirna-fastq-counts/bin:${PATH}"
# Existing mount parents make file bind mounts predictable across Docker runtimes.
USER root
RUN mkdir -p /refs /config /inputs /outputs /cache /bowtie-index /manifest
USER $MAMBA_USER
WORKDIR /opt/mirna-pipeline
ENTRYPOINT []
CMD ["python3", "/opt/mirna-pipeline/scripts/pipeline.py", "--help"]