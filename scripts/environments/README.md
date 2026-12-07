# Conda環境定義

パイプラインで使用するConda環境のエクスポート/再構築手順。

## 環境一覧

| 環境名 | 用途 | 主要ツール |
|--------|------|-----------|
| `vep115` | VEPアノテーション | VEP 115, pysam, openpyxl |
| `slivar_env` | 遺伝形式解析 | slivar |
| `CNVkit_env` | CNV解析 | CNVkit |
| `exomiser` | 表現型駆動解析 | Java 17, Exomiser 14.0.2 |
| `manta_env` | SV検出 | Manta |
| `delly_env` | SV検出 | Delly |
| `smoove_env` | SV検出 | Smoove (Lumpy wrapper) |
| `survivor_env` | SV統合 | SURVIVOR |
| `phasing_env` | ハプロタイプ解析 | WhatsHap |
| `megane_env` | 移動因子解析 | MEGAnE |
| `wes` | QC・GATK | FastQC, fastp, GATK |
| `clincnv_r36` | 臨床CNV | ClinCNV |

## 環境のエクスポート

```bash
# 全環境を一括エクスポート
for env in vep115 slivar_env CNVkit_env exomiser manta_env delly_env smoove_env survivor_env phasing_env megane_env wes; do
    conda env export -n "$env" > "scripts/environments/${env}.yml" 2>/dev/null || echo "SKIP: $env"
done
```

## 環境の再構築

```bash
# 全環境を一括作成
for yml in scripts/environments/*.yml; do
    conda env create -f "$yml" || echo "FAILED: $yml"
done
```

## 注意事項

- `vep115`環境のactivateスクリプトには未定義変数があるため、`set +u`が必要
- `exomiser`環境はJava 17が必要（Exomiser 14.0.2の要件）
- GPUツール（Parabricks, DeepVariant）はDockerコンテナで提供
