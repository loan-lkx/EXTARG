FROM mambaorg/micromamba:1.5.10

LABEL org.opencontainers.image.title="EXTARG" \
      org.opencontainers.image.description="EXTreme-environment ARG locus attribution toolkit" \
      org.opencontainers.image.licenses="MIT"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /opt/extarg

# environment.yml 固定 BLAST+ 2.12 与 HMMER 3.4；资产数据库不随镜像分发，运行时挂载。
COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml README.md LICENSE THIRD_PARTY_LICENSES.md ./
COPY --chown=$MAMBA_USER:$MAMBA_USER assets/sources.json ./assets/sources.json
COPY --chown=$MAMBA_USER:$MAMBA_USER extarg ./extarg
COPY --chown=$MAMBA_USER:$MAMBA_USER scripts ./scripts
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml ./

RUN micromamba create -y -n extarg -f environment.yml \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/envs/extarg/bin:$PATH

USER root
RUN mkdir -p /work && chown "$MAMBA_USER:$MAMBA_USER" /work
USER $MAMBA_USER

WORKDIR /work

ENTRYPOINT ["extarg"]
CMD ["--help"]
