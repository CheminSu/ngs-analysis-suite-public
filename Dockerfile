###############################################################################
# NGS Analysis Suite v6.4.0 - Dockerfile
# 臨床ゲノム解析パイプライン用コンテナイメージ
#
# ビルド: docker build -t ngs-analysis-suite:6.4.0 .
# 実行:   docker-compose up
###############################################################################

FROM ubuntu:22.04 AS base

LABEL org.opencontainers.image.title="NGS Analysis Suite" \
      org.opencontainers.image.version="6.4.0" \
      org.opencontainers.image.description="Clinical WGS/WES analysis pipeline (Nextflow DSL2) + GUI suite" \
      org.opencontainers.image.source="https://github.com/CheminSu/ngs-analysis-suite-public" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.authors="Chemin Su"

# 非対話モード
ENV DEBIAN_FRONTEND=noninteractive
ENV TZ=Asia/Tokyo

# 基本パッケージ
RUN apt-get update && apt-get install -y --no-install-recommends \
    bash \
    coreutils \
    bc \
    curl \
    wget \
    git \
    bzip2 \
    gzip \
    pigz \
    tabix \
    samtools \
    bcftools \
    openjdk-17-jre-headless \
    python3 \
    python3-pip \
    && rm -rf /var/lib/apt/lists/*

# Miniconda インストール
RUN wget -q https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O /tmp/miniconda.sh \
    && bash /tmp/miniconda.sh -b -p /opt/miniconda3 \
    && rm /tmp/miniconda.sh
ENV PATH="/opt/miniconda3/bin:$PATH"

# Conda環境の作成（主要ツール）
COPY scripts/environments/ /tmp/envs/
RUN if [ -f /tmp/envs/vep115.yml ]; then conda env create -f /tmp/envs/vep115.yml; fi
RUN if [ -f /tmp/envs/slivar_env.yml ]; then conda env create -f /tmp/envs/slivar_env.yml; fi

# Python依存関係 (GUI 用 PyQt5・C ビルドが要る pyBigWig はコンテナでは除外)
COPY requirements.txt /tmp/requirements.txt
RUN grep -viE '^(PyQt5|pyBigWig|pytest|pytest-cov)\b' /tmp/requirements.txt > /tmp/req-container.txt \
    && pip3 install --no-cache-dir -r /tmp/req-container.txt \
    && rm /tmp/requirements.txt /tmp/req-container.txt

# パイプラインスクリプト
COPY scripts/ /opt/ngs/scripts/
COPY config/ /opt/ngs/config/
COPY nextflow/ /opt/ngs/nextflow/
COPY assets/ /opt/ngs/assets/
COPY LICENSE THIRD_PARTY_NOTICES.md /opt/ngs/

# 作業ディレクトリ
WORKDIR /data

# セキュリティ: 非rootユーザー
RUN groupadd -r ngs && useradd -r -g ngs -m ngs
RUN chown -R ngs:ngs /opt/ngs
USER ngs

# ENTRYPOINTラッパー: umaskはプロセス起動時に設定
COPY --chown=ngs:ngs docker/entrypoint.sh /opt/ngs/entrypoint.sh
RUN chmod +x /opt/ngs/entrypoint.sh

# ヘルスチェック
HEALTHCHECK --interval=60s --timeout=10s --retries=3 \
    CMD [ -f /opt/ngs/scripts/run_singleton_pipeline_v6_optimized.sh ] || exit 1

ENTRYPOINT ["/opt/ngs/entrypoint.sh"]
CMD ["/opt/ngs/scripts/run_singleton_pipeline_v6_optimized.sh"]
