# Deployment / 配布・別ハードでの実行 (Download → Configure → Run)

「GitHub にソースを置き、各自が最新版をダウンロードして、自分のハード・参照DBで動かす」
ための配布モデル。3本柱で構成する。

```
①コード配布(GitHub) → ②ハード適応(自動検出) → ③参照DB取得/更新(manifest+lock)
```

---

## ① コードの取得 (最新版 / 固定版)

### A. Nextflow で直接 (推奨: 版を固定して再現性確保)
```bash
# 安定版タグを指定して取得&実行 (GitHub Releases)
nextflow run CheminSu/ngs-analysis-suite-public -r v6.4.0 -profile conda --mode singleton --input samples.csv
# 最新 main を試す場合
nextflow run CheminSu/ngs-analysis-suite-public -r main  -profile conda ...
```
- 私的リポジトリのため、初回は SCM 認証が必要:
  `~/.nextflow/scm` に GitHub PAT を設定（[Nextflow docs: Git integration]）。
- **本番は必ずタグ (`-r vX.Y.Z`)** を使う。`main` は移動する標的。

### B. GUI で同期 (repo_sync)
`./launch_ngs_suite.sh sync` または ランチャの「GitHub同期」カード。
`git pull` → コードのみ rsync (参照/結果/患者データは除外) → 反映。

### リリース運用 (メンテナ向け)
```bash
# CHANGELOG 更新後
git tag -a v6.3.0 -m "..."; git push origin v6.3.0
gh release create v6.3.0 --notes-file CHANGELOG.md
```
manifest version は `nextflow/nextflow.config` の `manifest.version` と一致させる。

---

## ② ハードウェア適応 (Download したものを自分のハードに合わせる)

パイプラインは **ホスト資源を自動検出**して `max_cpus`/`max_memory` を決める
（`nextflow.config` の `autoDetectCpus()/autoDetectMemGb()`）。全プロセスは
`conf/base.config` の `check_max()` で**検出上限にキャップ**されるため、小さいマシンでも
過剰要求で落ちない。GPU の有無で Parabricks / GATK(CPU) を切替。

### 事前設定 (一度だけ)
```bash
# CPU/メモリ/GPU を検出して conf/hardware.config を生成
python3 scripts/setup/detect_hardware.py            # 書出し
python3 scripts/setup/detect_hardware.py --print    # プレビューのみ
python3 scripts/setup/detect_hardware.py --cpus 8 --mem-gb 32   # 手動上書き
```
- `conf/hardware.config` が存在すれば `nextflow.config` が**自動 include** し、自動検出既定を上書き。
- **git 管理外**（マシン固有）。GUI からは「ハードウェア検出」で同等操作（`detect()` / `write_config()`）。

### GPU / プロファイル
| 状況 | 実行例 |
|---|---|
| GPU あり (VRAM≥16GB, Parabricks) | `-profile singularity,gpu`（`use_gpu_gatk=true`） |
| GPU なし (CPU フォールバック) | `-profile conda`（`use_gpu_gatk=false`、GATK HaplotypeCaller） |
| 開発機 (24C/188GB/RTX5090) | `-profile local` |

`detect_hardware.py` が GPU を検出し `use_gpu_gatk` と推奨 profile を提示する。

---

## ③ 参照DB の取得・更新・バージョン固定

参照DBは巨大かつ**ライセンスが混在**するため、コードとは別に取得する。
マニフェスト `assets/references.manifest.tsv` を単一の真実として管理。

```bash
# essential(数GB) を取得。$REF は nextflow の params.ref_base
python3 scripts/setup/fetch_references.py --ref-base $REF --tier essential
# full(CADD/dbNSFP 等 数百GB) も含める
python3 scripts/setup/fetch_references.py --ref-base $REF --tier all --include-academic
# 存在/バージョン点検のみ
python3 scripts/setup/fetch_references.py --ref-base $REF --check
```
- 取得後 `$REF/references.lock`（sha256 + version + 取得日時）を生成 → **再現性**。
  出力Excelの "Database Versions" と突合可能。
- **更新運用**: ClinVar 等は定期再取得（毎週更新）。lock 差分で「新しくなった」ことを追跡。

### ライセンス区分 (重要)
| license | 例 | 扱い |
|---|---|---|
| `open` (再配布可) | ClinVar, gnomAD, GIAB, DELLY exclude | **自動DL** |
| `academic` (学術条件) | SpliceAI, CADD, dbNSFP, MITOMAP | 既定スキップ、`--include-academic` で取得試行（規約は各自確認） |
| `restricted` (有償/要ライセンス) | **HGMD**, **OMIM** | **自動化不可** — 各自ライセンスで取得し `$REF` に手動配置 |

> ⚠️ HGMD/OMIM は再配布不可。「DLして即動く」を100%にできない唯一の点。各自認証取得が前提。

---

## まとめ (別マシンでの最短手順)
```bash
# 1. コード取得
nextflow pull CheminSu/ngs-analysis-suite-public -r v6.4.0
# 2. ハード検出
python3 scripts/setup/detect_hardware.py
# 3. 参照DB (open) 取得 + 手動でHGMD/OMIM配置
python3 scripts/setup/fetch_references.py --ref-base $REF --tier essential
# 4. 実行 (GPUなし例)
nextflow run CheminSu/ngs-analysis-suite-public -r v6.4.0 -profile conda --mode singleton --input samples.csv
```
コンテナで環境差を無くすなら `-profile singularity`（`conf/singularity.config`, SHA固定）を併用。
