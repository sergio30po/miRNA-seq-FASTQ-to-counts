# Build locally, then record the resulting image digest with the analysis.
# This image contains software and scripts, never sequencing data or references.
FROM mambaorg/micromamba:2.0.5

COPY --chown=$MAMBA_USER:$MAMBA_USER env/environment.yml /tmp/environment.yml
RUN micromamba create --yes --file /tmp/environment.yml \
    && micromamba clean --all --yes

COPY --chown=$MAMBA_USER:$MAMBA_USER scripts/ /opt/mirna-pipeline/scripts/
ENV PATH="/opt/conda/envs/mirna-fastq-counts/bin:${PATH}"
WORKDIR /opt/mirna-pipeline
ENTRYPOINT []
CMD ["python3", "/opt/mirna-pipeline/scripts/pipeline.py", "--help"]