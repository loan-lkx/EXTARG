FROM python:3.11-slim

LABEL org.opencontainers.image.title="EXTARG" \
      org.opencontainers.image.description="EXTreme-environment ARG locus attribution toolkit" \
      org.opencontainers.image.licenses="MIT"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# 固定外部工具版本：BLAST+ 与 HMMER。资产数据库不随镜像分发，运行时挂载。
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ncbi-blast+ \
        hmmer \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/extarg

COPY pyproject.toml README.md LICENSE THIRD_PARTY_LICENSES.md ./
COPY extarg ./extarg
COPY scripts ./scripts

RUN pip install --no-cache-dir .

WORKDIR /work

ENTRYPOINT ["extarg"]
CMD ["--help"]
