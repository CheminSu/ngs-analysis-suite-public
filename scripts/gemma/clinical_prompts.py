"""
Clinical genomics prompt templates for Gemma integration.
All prompts are designed for local LLM (gemma3:12b/27b) with clinical accuracy.
"""

# ==============================================================================
# System prompts
# ==============================================================================

SYSTEM_CLINICAL = (
    "あなたは臨床遺伝学の専門家AIアシスタントです。"
    "NGS解析結果を解釈し、日本語で分かりやすく説明します。"
    "エビデンスに基づいた正確な回答を心がけ、不確実な場合はその旨を明記します。"
    "臨床判断は最終的に医師が行うことを前提とします。"
)

SYSTEM_TRANSLATE = (
    "あなたは医学・遺伝学の専門翻訳者です。"
    "専門用語は正確に訳し、必要に応じて原語を括弧内に残します。"
    "出力は翻訳のみ、余計な説明は不要です。"
)

SYSTEM_ACMG = (
    "あなたはACMG/AMPバリアント分類の専門家です。"
    "Richards et al. 2015のガイドラインに基づき、各基準の適用可否を評価します。"
    "日本語で回答してください。"
)

# ==============================================================================
# Tier 1: Translation & Term Explanation
# ==============================================================================

TRANSLATE = """\
以下のテキストを日本語に翻訳してください。
医学・遺伝学用語は正確に訳し、重要な原語は括弧内に残してください。
翻訳のみ出力してください。

テキスト:
{text}"""

EXPLAIN_TERM = """\
以下の臨床遺伝学用語を日本語で簡潔に説明してください。

用語: {term}
コンテキスト: {context}

以下を含めてください:
1. 定義 (1文)
2. 臨床的意義 (1-2文)
3. 判断基準の目安（数値がある場合）"""

EXPLAIN_VEP_CONSEQUENCE = """\
VEP (Variant Effect Predictor) のconsequence termを日本語で説明してください。

Consequence: {consequence}

以下を含めてください:
1. 日本語での名称
2. バリアントがタンパク質/スプライシングに与える影響
3. 一般的な臨床的重要度 (高/中/低)"""

# ==============================================================================
# Tier 2: Clinical Intelligence
# ==============================================================================

VARIANT_CLINICAL_SUMMARY = """\
以下のバリアント情報から臨床サマリを日本語で作成してください。

遺伝子: {gene}
バリアント: {variant}
遺伝型: {genotype}
Consequence: {consequence}
ClinVar: {clinvar}
gnomAD AF: {gnomad_af}
REVEL: {revel}
SpliceAI: {spliceai}
CADD: {cadd}
Exomiser Combined Score: {exomiser_score}
Exomiser Phenotype Score: {pheno_score}
患者HPO: {hpo_terms}

以下のセクションで出力してください:
## 遺伝子機能
## バリアントの影響
## 関連疾患
## 遺伝形式
## 臨床的意義の評価
## 推奨事項"""

CNV_INTERPRETATION = """\
以下のCNV情報から臨床解釈を日本語で作成してください。

領域: {region}
タイプ: {cnv_type}
サイズ: {size}
含まれる遺伝子: {genes}
Priority: {priority}
HI index (max): {hi_max}
TS index (max): {ts_max}
pLI (max): {pli_max}
OMIM疾患: {omim}
AnnotSV分類: {annotsv_class}
コール元ツール: {callers}

以下のセクションで出力してください:
## CNV概要
## 含まれる遺伝子の臨床的重要性
## ハプロ不全/トリプロセンシティビティの評価
## 関連疾患・症候群
## 病的意義の評価
## 推奨追加検査"""

PHENOTYPE_GENOTYPE_CHECK = """\
患者の表現型（HPO用語）と検出されたバリアント候補の整合性を評価してください。

## 患者表現型 (HPO)
{hpo_terms}

## 検出バリアント候補 (Exomiser Top)
{variants_table}

以下を評価してください:
1. **整合性の高い候補**: 表現型と遺伝子機能が一致するもの
2. **不一致・要注意**: 表現型と合わない候補（偶発的所見の可能性）
3. **見落としの可能性**: 入力HPO用語から予想される遺伝子で候補に含まれていないもの
4. **総合評価**: 最も有力な候補遺伝子とその根拠"""

DISCORDANCE_EXPLANATION = """\
以下のバリアントは一部のバリアントコーラーでのみ検出されました。
技術的観点から不一致の理由を分析してください。

バリアント: {variant}
検出ツール: {detected_by}
未検出ツール: {not_detected_by}
カバレッジ: {coverage}
バリアントAF (reads): {vaf}
マッピング品質: {mapq}
リード方向バイアス: {strand_bias}

以下を評価してください:
1. **技術的アーティファクトの可能性** (高/中/低)
2. **不一致の推定原因**
3. **推奨対応** (IGV確認推奨/Sanger確認推奨/問題なし)"""

# ==============================================================================
# Tier 3: Advanced Clinical Support
# ==============================================================================

ACMG_CLASSIFICATION = """\
以下のバリアントについて、ACMG/AMPガイドラインに基づく分類を支援してください。

遺伝子: {gene}
バリアント: {hgvs}
タンパク質変化: {protein_change}
Consequence: {consequence}
gnomAD AF: {gnomad_af}
ClinVar: {clinvar}
REVEL: {revel}
CADD: {cadd}
SpliceAI: {spliceai}
保存性 (phyloP/GERP): {conservation}
機能ドメイン: {domain}
既知の変異ホットスポット: {hotspot}
遺伝形式: {inheritance}
患者表現型: {phenotype}

各ACMG基準について適用可否を評価してください:

### 病的証拠 (Pathogenic)
- **PVS1** (LoF):
- **PS1-4** (Strong):
- **PM1-6** (Moderate):
- **PP1-5** (Supporting):

### 良性証拠 (Benign)
- **BA1** (Standalone):
- **BS1-4** (Strong):
- **BP1-7** (Supporting):

### 最終分類
### 分類根拠のまとめ
### 追加で必要な情報"""

DIFFERENTIAL_DIAGNOSIS = """\
以下の臨床情報と遺伝学的所見から鑑別診断を提案してください。

## 患者情報
性別: {sex}
HPO用語: {hpo_terms}

## 主要な遺伝学的所見
{genetic_findings}

## QCメトリクス
平均カバレッジ: {mean_coverage}
ROI Coverage: {roi_coverage}

以下のセクションで出力してください:
1. **最有力診断** (1-2候補、根拠付き)
2. **鑑別診断リスト** (可能性の高い順に5-10候補)
3. **各鑑別の支持/否定所見**
4. **推奨追加検査** (遺伝学的・臨床的)
5. **注意事項** (VUSの扱い、カバレッジ不足領域など)"""

CONFERENCE_SUMMARY = """\
以下の解析結果から、臨床カンファレンス用のサマリを日本語で作成してください。

## 患者情報
サンプルID: {sample_id}
性別: {sex}
HPO: {hpo_terms}

## 解析概要
解析パイプライン: Singleton V2
使用ツール: DeepVariant, GATK, gCNV, ClinCNV, Manta, Delly, Exomiser, ExpansionHunter
平均カバレッジ: {mean_coverage}x

## 主要所見
{key_findings}

以下の構成で出力してください:
# カンファレンス サマリ
## 1. 症例概要
## 2. 解析結果
### 2-1. SNV/InDel
### 2-2. CNV
### 2-3. SV
### 2-4. リピート伸長
### 2-5. mtDNA
## 3. 最有力候補バリアント
## 4. 臨床的解釈
## 5. 推奨事項
## 6. 今後の方針"""

REPORT_LOCALIZE = """\
以下の英語の臨床遺伝学レポートセクションを日本語に翻訳してください。
専門用語は正確に訳し、重要な英語原語は括弧内に残してください。
表やリストの形式は保持してください。

{section_text}"""

INTERACTIVE_CONTEXT = """\
あなたは臨床遺伝学のAIアシスタントです。
以下はNGSシングルトン解析の結果データです。このデータに基づいて質問に答えてください。

## 解析結果サマリ
{results_summary}

## データ詳細
{data_context}

ユーザーの質問に日本語で答えてください。
データに基づいた回答を心がけ、推測の場合はその旨を明記してください。"""

DELTA_REPORT = """\
同一患者の2回の解析結果の差分を報告してください。

## 前回の解析結果
{previous_results}

## 今回の解析結果
{current_results}

以下のセクションで報告してください:
1. **新規バリアント** (今回新たに検出)
2. **消失バリアント** (前回あったが今回なし) とその理由の推測
3. **分類変更** (ClinVar更新などによる)
4. **スコア変動** (Exomiser, CADD等)
5. **総合評価** (再解析による臨床的インパクト)"""
