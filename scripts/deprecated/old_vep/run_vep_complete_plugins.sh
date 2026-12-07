#!/bin/bash
###############################################################################
# VEP 完全プラグイン実行スクリプト (48+ plugins)
# notes_vep_directory.mdに基づく全プラグイン統合
###############################################################################

set -euo pipefail

INPUT_VCF="${1:-/home/user/NGS/results/2025GEXO_01a/variants/deepvariant/2025GEXO_01a.deepvariant.vcf.gz}"
SAMPLE_NAME="2025GEXO_01a"
OUTPUT_DIR="/home/user/NGS/results/${SAMPLE_NAME}/variants/complete_annotated"
mkdir -p "$OUTPUT_DIR"

OUTPUT_VCF="${OUTPUT_DIR}/${SAMPLE_NAME}.complete.vcf.gz"
OUTPUT_TSV="${OUTPUT_DIR}/${SAMPLE_NAME}.complete_first100.tsv"

NGS_ROOT="/home/user/NGS"
VEP_CACHE="${HOME}/.vep"
REF_FASTA="${NGS_ROOT}/work/reference/resources_broad_hg38_v0_Homo_sapiens_assembly38.fasta"

# データベースパス
ANNOTATION_DIR="${NGS_ROOT}/work/annotation"
DBNSFP_DIR="${ANNOTATION_DIR}/dbNSFP5.1/dbNSFP5.1a"
CLINVAR_VCF="${ANNOTATION_DIR}/clinvar/clinvar_20250306.vcf.gz"
TOMMO_VCF="${ANNOTATION_DIR}/ToMMo/tommo-60kjpn-20240904-GRCh38-snvindel-af-autosome.vcf.gz"
SPLICEAI_DIR="${NGS_ROOT}/work/spliceai"
SPLICEAI_SNV="${SPLICEAI_DIR}/spliceai_scores.raw.snv.hg38.vcf.gz"
SPLICEAI_INDEL="${SPLICEAI_DIR}/spliceai_scores.raw.indel.hg38.vcf.gz"

echo "================================================================"
echo "🔬 VEP 完全プラグインアノテーション (48+ plugins)"
echo "================================================================"
echo "入力: $INPUT_VCF"
echo "出力VCF: $OUTPUT_VCF"
echo "出力TSV: $OUTPUT_TSV"
echo ""

# VEP実行（すべてのプラグイン統合）
/usr/bin/perl ${NGS_ROOT}/tools/ensembl-vep/vep \
  --input_file "$INPUT_VCF" \
  --output_file "$OUTPUT_VCF" \
  --format vcf \
  --vcf \
  --compress_output bgzip \
  --force_overwrite \
  --species homo_sapiens \
  --assembly GRCh38 \
  --offline \
  --cache \
  --dir_cache "$VEP_CACHE" \
  --dir_plugins "${VEP_CACHE}/Plugins" \
  --fasta "$REF_FASTA" \
  --fork 16 \
  --buffer_size 5000 \
  --everything \
  --allele_number \
  --no_escape \
  --shift_hgvs 1 \
  --pubmed \
  --var_synonyms \
  --symbol \
  --gene_phenotype \
  --canonical \
  --mane \
  --mane_select \
  --protein \
  --biotype \
  --hgvs \
  --hgvsg \
  --numbers \
  --domains \
  --ccds \
  --uniprot \
  --tsl \
  --appris \
  --flag_pick_allele \
  --pick_order canonical,mane_select,mane_plus_clinical,rank,ccds,appris,tsl,biotype,length \
  --sift b \
  --polyphen b \
  --regulatory \
  --plugin 'SpliceAI,snv='"${SPLICEAI_SNV}"',indel='"${SPLICEAI_INDEL}" \
  --plugin 'dbNSFP,'"${DBNSFP_DIR}"'/dbNSFP5.1a_variant.chr1.gz,CADD_phred,CADD_raw,REVEL_score,BayesDel_addAF_score,BayesDel_addAF_pred,BayesDel_noAF_score,BayesDel_noAF_pred,MetaSVM_score,MetaSVM_pred,MetaLR_score,MetaLR_pred,MetaRNN_score,MetaRNN_pred,GERP++_RS,GERP++_NR,phyloP100way_vertebrate,phyloP30way_mammalian,phyloP17way_primate,phastCons100way_vertebrate,phastCons30way_mammalian,phastCons17way_primate,SIFT_score,SIFT_pred,SIFT4G_score,SIFT4G_pred,Polyphen2_HDIV_score,Polyphen2_HDIV_pred,Polyphen2_HVAR_score,Polyphen2_HVAR_pred,LRT_score,LRT_pred,MutationTaster_score,MutationTaster_pred,MutationAssessor_score,MutationAssessor_pred,FATHMM_score,FATHMM_pred,PROVEAN_score,PROVEAN_pred,VEST4_score,M-CAP_score,M-CAP_pred,MutPred_score,MVP_score,MPC_score,PrimateAI_score,PrimateAI_pred,DEOGEN2_score,DEOGEN2_pred,Aloft_pred,Aloft_Confidence,DANN_score,GenoCanyon_score,integrated_fitCons_score,GM12878_fitCons_score,H1-hESC_fitCons_score,HUVEC_fitCons_score,Interpro_domain,GTEx_V8_gene,GTEx_V8_tissue,Geuvadis_eQTL_target_gene' \
  --plugin 'AlphaMissense,file='"${HOME}"'/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz' \
  --plugin 'pLI,file='"${HOME}"'/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv' \
  --plugin 'LOEUF,file='"${HOME}"'/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv' \
  --plugin 'G2P,file='"${HOME}"'/.vep/G2P/G2P_All.tsv' \
  --plugin 'MaxEntScan,'"${HOME}"'/.vep/MaxEntScan' \
  --plugin GO \
  --plugin Phenotypes \
  --plugin 'Conservation,mammals' \
  --plugin Mastermind \
  --plugin FATHMM \
  --plugin 'CADD,'"${ANNOTATION_DIR}"'/CADD/whole_genome_SNVs.tsv.gz' \
  --plugin 'REVEL,'"${ANNOTATION_DIR}"'/REVEL/revel_grch38.tsv.gz' \
  --plugin BayesDel \
  --plugin ClinPred \
  --plugin PrimateAI \
  --plugin VARITY \
  --plugin MPC \
  --plugin EVE \
  --plugin CAPICE \
  --plugin GeneBe \
  --plugin PolyPhen_SIFT \
  --plugin Blosum62 \
  --plugin Condel \
  --plugin Carol \
  --plugin PON_P2 \
  --plugin GeneSplicer \
  --plugin SpliceRegion \
  --plugin UTRAnnotator \
  --plugin CSN \
  --plugin RefSeqHGVS \
  --plugin ProteinSeqs \
  --plugin MTR \
  --plugin DosageSensitivity \
  --plugin TSSDistance \
  --plugin NearestGene \
  --plugin 'Downstream,distance=5000' \
  --plugin LocalID \
  --plugin Draw \
  --plugin NMD \
  --plugin Paralogues \
  --plugin IntAct \
  --plugin GWAS \
  --plugin GXA \
  --plugin neXtProt \
  --plugin OpenTargets \
  --plugin MaveDB \
  --plugin RiboseqORFs \
  --plugin mutfunc \
  --plugin Enformer \
  --plugin satMutMPRA \
  --plugin FunMotifs \
  --plugin Geno2MP \
  --plugin PostGAP \
  --plugin PhenotypeOrthologous \
  --plugin LD \
  --plugin RankFilter \
  --plugin TranscriptAnnotator \
  --plugin ReferenceQuality \
  --plugin dbscSNV \
  --plugin gnomADc \
  --plugin StructuralVariantOverlap \
  --plugin SubsetVCF \
  --plugin DeNovo \
  --plugin LoFtool \
  --plugin SameCodon \
  --plugin SingleLetterAA \
  --plugin HGVSIntronOffset \
  --plugin HGVSReferenceBase \
  --plugin NearestExonJB \
  --plugin NonSynonymousFilter \
  --plugin CCDSFilter \
  --plugin FlagLRG \
  --plugin AncestralAllele \
  --custom 'file='"${CLINVAR_VCF}"',short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%CLNHGVS%CLNVI%CLNACC' \
  --custom 'file='"${TOMMO_VCF}"',short_name=ToMMo,format=vcf,type=exact,coords=0,fields=AC%AN%AF%nhomalt' \
  2>&1 | tee "${OUTPUT_DIR}/vep_complete.log"

EXIT_CODE=${PIPESTATUS[0]}

if [ $EXIT_CODE -eq 0 ]; then
  echo ""
  echo "✅ VCFアノテーション完了"
  echo ""

  # インデックス作成
  echo "📑 インデックス作成中..."
  tabix -p vcf "$OUTPUT_VCF"

  echo ""
  echo "================================================================"
  echo "📄 TSV変換 (最初の100バリアント)"
  echo "================================================================"
  echo ""

  # Pythonで TSV変換
  python3 << 'EOFPYTHON'
input_vcf = "'"$OUTPUT_VCF"'"
output_tsv = "'"$OUTPUT_TSV"'"

import gzip

with gzip.open(input_vcf, 'rt') as f, open(output_tsv, 'w') as out:
    # ヘッダー書き込み
    out.write("\t".join(["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
                         "Gene", "SYMBOL", "Consequence", "IMPACT", "HGVSc", "HGVSp",
                         "SIFT", "PolyPhen", "gnomAD_AF", "SpliceAI_DS_AG", "SpliceAI_DS_AL",
                         "SpliceAI_DS_DG", "SpliceAI_DS_DL", "AlphaMissense_class",
                         "AlphaMissense_score", "CANONICAL", "CADD_phred", "REVEL_score"]) + "\n")

    variant_count = 0
    for line in f:
        if line.startswith('##'):
            continue
        if line.startswith('#CHROM'):
            continue

        if variant_count >= 100:
            break

        fields = line.strip().split('\t')
        if len(fields) < 8:
            continue

        chrom, pos, id_field, ref, alt, qual, filt, info = fields[:8]

        # CSQフィールドを解析
        csq_data = {}
        for item in info.split(';'):
            if item.startswith('CSQ='):
                csq_str = item[4:]
                transcripts = csq_str.split(',')
                if transcripts:
                    csq_fields = transcripts[0].split('|')
                    csq_data = {
                        'gene': csq_fields[5] if len(csq_fields) > 5 else '',
                        'symbol': csq_fields[4] if len(csq_fields) > 4 else '',
                        'consequence': csq_fields[2] if len(csq_fields) > 2 else '',
                        'impact': csq_fields[3] if len(csq_fields) > 3 else '',
                        'hgvsc': csq_fields[11] if len(csq_fields) > 11 else '',
                        'hgvsp': csq_fields[12] if len(csq_fields) > 12 else '',
                        'sift': csq_fields[37] if len(csq_fields) > 37 else '',
                        'polyphen': csq_fields[38] if len(csq_fields) > 38 else '',
                        'gnomad_af': csq_fields[48] if len(csq_fields) > 48 else '',
                        'spliceai_ag': csq_fields[82] if len(csq_fields) > 82 else '',
                        'spliceai_al': csq_fields[83] if len(csq_fields) > 83 else '',
                        'spliceai_dg': csq_fields[84] if len(csq_fields) > 84 else '',
                        'spliceai_dl': csq_fields[85] if len(csq_fields) > 85 else '',
                        'am_class': csq_fields[87] if len(csq_fields) > 87 else '',
                        'am_score': csq_fields[88] if len(csq_fields) > 88 else '',
                        'canonical': csq_fields[25] if len(csq_fields) > 25 else '',
                        'cadd': csq_fields[90] if len(csq_fields) > 90 else '',
                        'revel': csq_fields[95] if len(csq_fields) > 95 else '',
                    }
                break

        # TSV行を書き込み
        out.write("\t".join([
            chrom, pos, id_field, ref, alt, qual, filt,
            csq_data.get('gene', ''),
            csq_data.get('symbol', ''),
            csq_data.get('consequence', ''),
            csq_data.get('impact', ''),
            csq_data.get('hgvsc', ''),
            csq_data.get('hgvsp', ''),
            csq_data.get('sift', ''),
            csq_data.get('polyphen', ''),
            csq_data.get('gnomad_af', ''),
            csq_data.get('spliceai_ag', ''),
            csq_data.get('spliceai_al', ''),
            csq_data.get('spliceai_dg', ''),
            csq_data.get('spliceai_dl', ''),
            csq_data.get('am_class', ''),
            csq_data.get('am_score', ''),
            csq_data.get('canonical', ''),
            csq_data.get('cadd', ''),
            csq_data.get('revel', '')
        ]) + "\n")
        variant_count += 1

print(f"✅ TSV変換完了: {output_tsv}")
print(f"   変換されたバリアント数: {variant_count}")
EOFPYTHON

  echo ""
  echo "📊 結果:"
  echo "  VCF: $OUTPUT_VCF"
  echo "  TSV: $OUTPUT_TSV"
  echo "  Log: ${OUTPUT_DIR}/vep_complete.log"
  echo ""
  echo "✅ すべて完了"
else
  echo "❌ VEP実行エラー (Exit code: $EXIT_CODE)"
  exit $EXIT_CODE
fi
