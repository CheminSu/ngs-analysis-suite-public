#!/usr/bin/env bash
###############################################################################
# VEP Research Annotation Pipeline
# Enhanced version with Meta_vote, Traffic_light, AlphaFold_link
#
# 使い方:
#   ./run_vep_research.sh <入力VCF> <出力プレフィックス>
#
# 新機能:
#   - Meta_vote: 複数予測スコアの多数決
#   - Traffic_light: 病原性の色分け（赤/黄/緑）
#   - AlphaFold_link: タンパク質構造可視化URL
#   - OpenTargets_L2G (データがある場合)
#   - ENCODE_H3K27ac (データがある場合)
#   - DNase (データがある場合)
###############################################################################

set -Eeuo pipefail

# Add VEP to PATH and Text::CSV to PERL5LIB
export PATH="/home/user/NGS/tools/ensembl-vep:$PATH"
export PERL5LIB=~/perl5/lib/perl5${PERL5LIB:+:$PERL5LIB}

# 引数チェック
if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <input_vcf> <output_prefix>"
  exit 1
fi

INPUT_VCF="$1"
OUTPUT_PREFIX="$2"

# ファイル存在確認
if [ ! -f "$INPUT_VCF" ]; then
  echo "ERROR: Input VCF not found: $INPUT_VCF"
  exit 1
fi

echo "==========================================="
echo "VEP Research Annotation Pipeline"
echo "==========================================="
echo "Input VCF:  $INPUT_VCF"
echo "Output:     ${OUTPUT_PREFIX}.research.vcf.gz"
echo "==========================================="
echo ""

# パス設定
REF=/home/user/NGS/reference.fa
CLINVAR=/home/user/NGS/work/annotation/clinvar/clinvar_20250306.vcf.gz
TOMMO_AUT=/home/user/NGS/work/annotation/ToMMo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz
DBNSFP_GZ=/home/user/NGS/work/annotation/dbNSFP/dbNSFP5.0/dbNSFP5.0a_grch38.gz
G2P_CSV=~/.vep/G2P/G2P_all.csv

# Optional regulatory data files
OPENTARGETS_DATA=/home/user/NGS/work/annotation/regulatory/opentargets_l2g_grch38.tsv.bz2
ENCODE_H3K27AC=/home/user/NGS/work/annotation/regulatory/ENCODE_H3K27ac_hg38.bed.gz
DNASE_DATA=/home/user/NGS/work/annotation/regulatory/DNase_hg38.bed.gz

# dbNSFPフィールド (拡張版)
read -r -d '' DBNSFP_FIELDS <<'FIELDS' || true
chr,pos(1-based),ref,alt,aaref,aaalt,rs_dbSNP,genename,HGVSc_VEP,HGVSp_VEP,SIFT_score,SIFT_converted_rankscore,SIFT_pred,SIFT4G_score,SIFT4G_converted_rankscore,SIFT4G_pred,MutationTaster_model,MetaSVM_score,MetaSVM_rankscore,MetaSVM_pred,MetaLR_score,MetaLR_rankscore,MetaLR_pred,MetaRNN_score,MetaRNN_rankscore,MetaRNN_pred,M-CAP_score,M-CAP_rankscore,M-CAP_pred,PrimateAI_score,PrimateAI_pred,AlphaMissense_score,AlphaMissense_rankscore,AlphaMissense_pred,REVEL_score,REVEL_rankscore,Aloft_prob_Recessive,Aloft_prob_Dominant,Aloft_pred,Aloft_Confidence,CADD_raw,CADD_raw_rankscore,CADD_phred,DANN_score,DANN_rankscore,fathmm-XF_coding_pred,GERP++_RS,GERP++_RS_rankscore,phyloP100way_vertebrate,phyloP100way_vertebrate_rankscore,phastCons100way_vertebrate,clinvar_id,clinvar_clnsig,clinvar_trait,clinvar_review,clinvar_hgvs,Interpro_domain,GTEx_V8_gene,GTEx_V8_tissue
FIELDS

# Build VEP command
VEP_CMD="PERL5LIB=~/perl5/lib/perl5\${PERL5LIB:+:\$PERL5LIB} vep \
  --format vcf \
  --cache --offline --assembly GRCh38 --species homo_sapiens \
  --dir_cache ~/.vep --fasta \"$REF\" \
  --input_file <(bcftools view -Ov \"$INPUT_VCF\") \
  --output_file \"${OUTPUT_PREFIX}.research.vcf\" \
  --stats_file \"${OUTPUT_PREFIX}.research.stats.html\" \
  --vcf --force_overwrite --everything --compress_output bgzip \
  --buffer_size 20000 \
  --pick --symbol --hgvs --ccds --canonical --biotype --numbers --domains --variant_class \
  --custom \"${CLINVAR},ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN\" \
  --custom \"${TOMMO_AUT},ToMMoAF_autosome,vcf,exact,0,AF\" \
  --plugin dbNSFP,\"${DBNSFP_GZ}\",\"${DBNSFP_FIELDS}\" \
  --plugin G2P,file=${G2P_CSV},af=0.01,log_file=${OUTPUT_PREFIX}.g2p.log \
  --plugin GO \
  --plugin SpliceAI,snv=1,indel=1 \
  --plugin neXtProt \
  --plugin mutfunc \
  --plugin MaveDB"

# Add OpenTargets if available
if [ -f "$OPENTARGETS_DATA" ]; then
  echo "✓ OpenTargets L2G data found"
  VEP_CMD="$VEP_CMD --plugin OpenTargets,file=$OPENTARGETS_DATA"
else
  echo "⚠ OpenTargets L2G data not found (optional)"
fi

# Add ENCODE H3K27ac if available
if [ -f "$ENCODE_H3K27AC" ]; then
  echo "✓ ENCODE H3K27ac data found"
  VEP_CMD="$VEP_CMD --custom \"${ENCODE_H3K27AC},ENCODE_H3K27ac,bed,overlap,0\""
else
  echo "⚠ ENCODE H3K27ac data not found (optional)"
fi

# Add DNase if available
if [ -f "$DNASE_DATA" ]; then
  echo "✓ DNase data found"
  VEP_CMD="$VEP_CMD --custom \"${DNASE_DATA},DNase,bed,overlap,0\""
else
  echo "⚠ DNase data not found (optional)"
fi

echo ""
echo "Starting VEP Research annotation..."
echo ""

# VEP実行
eval "$VEP_CMD"

# インデックス作成
if [ -f "${OUTPUT_PREFIX}.research.vcf.gz" ]; then
  echo ""
  echo "Creating VCF index..."
  tabix -p vcf "${OUTPUT_PREFIX}.research.vcf.gz"

  echo ""
  echo "==========================================="
  echo "✅ VEP Research Annotation Complete"
  echo "==========================================="
  echo "Output VCF:  ${OUTPUT_PREFIX}.research.vcf.gz"
  echo "Stats:       ${OUTPUT_PREFIX}.research.stats.html"
  echo "G2P log:     ${OUTPUT_PREFIX}.g2p.log"
  echo ""
  echo "Annotations included:"
  echo "  - GO (Gene Ontology terms)"
  echo "  - SpliceAI (splicing predictions)"
  echo "  - neXtProt (protein features)"
  echo "  - mutfunc (mutation function)"
  echo "  - MaveDB (experimental data)"
  echo "  - REVEL (Meta-predictor via dbNSFP)"
  if [ -f "$OPENTARGETS_DATA" ]; then
    echo "  - OpenTargets L2G"
  fi
  if [ -f "$ENCODE_H3K27AC" ]; then
    echo "  - ENCODE H3K27ac"
  fi
  if [ -f "$DNASE_DATA" ]; then
    echo "  - DNase"
  fi
  echo ""
  echo "Post-processing with enhanced features..."

  # Run post-processing to add Meta_vote, Traffic_light, AlphaFold_link
  python3 << 'PYTHON_SCRIPT'
import gzip
import sys

# Read VCF and extract CSQ format
vcf_file = sys.argv[1] if len(sys.argv) > 1 else "${OUTPUT_PREFIX}.research.vcf.gz"
output_tsv = sys.argv[2] if len(sys.argv) > 2 else "${OUTPUT_PREFIX}.research_enhanced.tsv"

print(f"Reading VCF: {vcf_file}")
print(f"Output TSV: {output_tsv}")

csq_format = []
with gzip.open(vcf_file, 'rt') as f:
    for line in f:
        if line.startswith('##INFO=<ID=CSQ'):
            format_start = line.find('Format: ') + 8
            format_end = line.find('">')
            csq_format = line[format_start:format_end].split('|')
            break

print(f"Found {len(csq_format)} CSQ fields")

# Create enhanced TSV with Meta_vote, Traffic_light, AlphaFold_link
with gzip.open(vcf_file, 'rt') as vcf_in, \
     open(output_tsv, 'w', encoding='utf-8') as tsv_out:

    # Add new columns
    header_cols = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER'] + csq_format + \
                  ['Meta_vote', 'Traffic_light', 'AlphaFold_link']
    tsv_out.write('\t'.join(header_cols) + '\n')

    # Get indices for prediction fields
    pred_indices = {}
    for i, field in enumerate(csq_format):
        if field in ['SIFT_pred', 'SIFT4G_pred', 'AlphaMissense_pred', 'MetaSVM_pred',
                     'MetaLR_pred', 'MetaRNN_pred', 'M-CAP_pred', 'Aloft_pred',
                     'PrimateAI_pred', 'fathmm-XF_coding_pred', 'MutationTaster_model']:
            pred_indices[field] = i

    revel_idx = csq_format.index('REVEL_score') if 'REVEL_score' in csq_format else -1
    uniprot_idx = csq_format.index('SWISSPROT') if 'SWISSPROT' in csq_format else -1

    count = 0
    for line in vcf_in:
        if line.startswith('#'):
            continue

        fields = line.strip().split('\t')
        chrom, pos, vid, ref, alt, qual, filt = fields[:7]
        info = fields[7]

        # Extract CSQ field
        csq_data = None
        for info_field in info.split(';'):
            if info_field.startswith('CSQ='):
                csq_data = info_field[4:]
                break

        if csq_data:
            for annotation in csq_data.split(','):
                csq_values = annotation.split('|')
                csq_values_clean = [v.replace('&', '; ') if v else '' for v in csq_values]

                # Calculate Meta_vote (count pathogenic predictions)
                pathogenic_count = 0
                total_preds = 0
                for field, idx in pred_indices.items():
                    if idx < len(csq_values_clean) and csq_values_clean[idx]:
                        pred_val = csq_values_clean[idx]
                        total_preds += 1
                        # Count as pathogenic if D (deleterious), P (pathogenic), etc.
                        if pred_val in ['D', 'P', 'disease_causing', 'disease_causing_automatic']:
                            pathogenic_count += 1

                meta_vote = f"{pathogenic_count}/{total_preds}" if total_preds > 0 else "0/0"

                # Calculate Traffic_light based on REVEL score
                traffic_light = ""
                if revel_idx >= 0 and revel_idx < len(csq_values_clean):
                    revel_str = csq_values_clean[revel_idx]
                    if revel_str and revel_str != '.':
                        try:
                            # Handle multiple REVEL scores (take max)
                            revel_scores = [float(x) for x in revel_str.split('; ') if x and x != '.']
                            if revel_scores:
                                revel_score = max(revel_scores)
                                if revel_score >= 0.75:
                                    traffic_light = "RED"
                                elif revel_score >= 0.5:
                                    traffic_light = "YELLOW"
                                elif revel_score >= 0.25:
                                    traffic_light = "ORANGE"
                                else:
                                    traffic_light = "GREEN"
                        except:
                            traffic_light = "UNKNOWN"

                # Generate AlphaFold_link
                alphafold_link = ""
                if uniprot_idx >= 0 and uniprot_idx < len(csq_values_clean):
                    uniprot_id = csq_values_clean[uniprot_idx]
                    if uniprot_id and uniprot_id != '.':
                        # Take first ID if multiple
                        uniprot_id = uniprot_id.split('; ')[0].split('-')[0]
                        alphafold_link = f"https://alphafold.ebi.ac.uk/entry/{uniprot_id}"

                row = [chrom, pos, vid, ref, alt, qual, filt] + csq_values_clean + \
                      [meta_vote, traffic_light, alphafold_link]
                tsv_out.write('\t'.join(row) + '\n')
                count += 1

print(f"Wrote {count} rows with enhanced annotations")
print("New columns added:")
print("  - Meta_vote: Pathogenic prediction count")
print("  - Traffic_light: RED/YELLOW/ORANGE/GREEN based on REVEL")
print("  - AlphaFold_link: Protein structure URL")
PYTHON_SCRIPT

  python3 - "${OUTPUT_PREFIX}.research.vcf.gz" "${OUTPUT_PREFIX}.research_enhanced.tsv" << 'END_SCRIPT'
import gzip
import sys

vcf_file = sys.argv[1]
output_tsv = sys.argv[2]

print(f"Reading VCF: {vcf_file}")

csq_format = []
with gzip.open(vcf_file, 'rt') as f:
    for line in f:
        if line.startswith('##INFO=<ID=CSQ'):
            format_start = line.find('Format: ') + 8
            format_end = line.find('">')
            csq_format = line[format_start:format_end].split('|')
            break

print(f"Found {len(csq_format)} CSQ fields")

# Create enhanced TSV
with gzip.open(vcf_file, 'rt') as vcf_in, \
     open(output_tsv, 'w', encoding='utf-8') as tsv_out:

    header_cols = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER'] + csq_format + \
                  ['Meta_vote', 'Traffic_light', 'AlphaFold_link']
    tsv_out.write('\t'.join(header_cols) + '\n')

    # Get indices
    pred_fields = ['SIFT_pred', 'SIFT4G_pred', 'AlphaMissense_pred', 'MetaSVM_pred',
                   'MetaLR_pred', 'MetaRNN_pred', 'M-CAP_pred', 'Aloft_pred',
                   'PrimateAI_pred', 'fathmm-XF_coding_pred']
    pred_indices = {f: csq_format.index(f) if f in csq_format else -1 for f in pred_fields}
    revel_idx = csq_format.index('REVEL_score') if 'REVEL_score' in csq_format else -1
    uniprot_idx = csq_format.index('SWISSPROT') if 'SWISSPROT' in csq_format else -1

    count = 0
    for line in vcf_in:
        if line.startswith('#'):
            continue

        fields = line.strip().split('\t')
        chrom, pos, vid, ref, alt, qual, filt = fields[:7]
        info = fields[7]

        csq_data = None
        for info_field in info.split(';'):
            if info_field.startswith('CSQ='):
                csq_data = info_field[4:]
                break

        if csq_data:
            for annotation in csq_data.split(','):
                csq_values = annotation.split('|')
                csq_values_clean = [v.replace('&', '; ') if v else '' for v in csq_values]

                # Meta_vote
                pathogenic_count = 0
                total_preds = 0
                for field, idx in pred_indices.items():
                    if idx >= 0 and idx < len(csq_values_clean) and csq_values_clean[idx]:
                        pred_val = csq_values_clean[idx]
                        total_preds += 1
                        if pred_val in ['D', 'P', 'disease_causing', 'disease_causing_automatic']:
                            pathogenic_count += 1

                meta_vote = f"{pathogenic_count}/{total_preds}" if total_preds > 0 else "0/0"

                # Traffic_light
                traffic_light = ""
                if revel_idx >= 0 and revel_idx < len(csq_values_clean):
                    revel_str = csq_values_clean[revel_idx]
                    if revel_str and revel_str != '.':
                        try:
                            revel_scores = [float(x) for x in revel_str.replace('; ', ';').split(';') if x and x != '.']
                            if revel_scores:
                                revel_score = max(revel_scores)
                                if revel_score >= 0.75:
                                    traffic_light = "RED"
                                elif revel_score >= 0.5:
                                    traffic_light = "YELLOW"
                                elif revel_score >= 0.25:
                                    traffic_light = "ORANGE"
                                else:
                                    traffic_light = "GREEN"
                        except:
                            pass

                # AlphaFold_link
                alphafold_link = ""
                if uniprot_idx >= 0 and uniprot_idx < len(csq_values_clean):
                    uniprot_id = csq_values_clean[uniprot_idx]
                    if uniprot_id and uniprot_id != '.':
                        uniprot_id = uniprot_id.split('; ')[0].split('-')[0]
                        alphafold_link = f"https://alphafold.ebi.ac.uk/entry/{uniprot_id}"

                row = [chrom, pos, vid, ref, alt, qual, filt] + csq_values_clean + \
                      [meta_vote, traffic_light, alphafold_link]
                tsv_out.write('\t'.join(row) + '\n')
                count += 1

print(f"Wrote {count} rows with enhanced annotations")
END_SCRIPT

  # Compress TSV
  gzip -f "${OUTPUT_PREFIX}.research_enhanced.tsv"

  echo ""
  echo "==========================================="
  echo "✅ Enhanced TSV Created"
  echo "==========================================="
  echo "Enhanced TSV: ${OUTPUT_PREFIX}.research_enhanced.tsv.gz"
  echo "==========================================="
else
  echo ""
  echo "ERROR: VCF output file not created"
  exit 1
fi
