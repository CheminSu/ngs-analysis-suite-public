process ACMG_SECONDARY_FINDINGS {
    tag "$meta.id"
    label 'process_medium'
    label 'conda_vep'
    publishDir "${params.outdir}/acmg_sf", mode: 'copy'

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*_acmg_sf.vcf.gz"),        emit: vcf
    tuple val(meta), path("*_acmg_sf_PLP.vcf.gz"),    emit: plp_vcf
    tuple val(meta), path("*_acmg_sf_report.tsv"),     emit: report
    tuple val(meta), path("*_acmg_sf_report.xlsx"),    emit: excel, optional: true
    path "versions.yml",                                emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    #!/bin/bash
    set -euo pipefail

    # ACMG SF v3.3 gene list (84 genes)
    # v3.3 additions: ABCD1, CYP27A1, PLN (already in prior list)
    # v3.2 additions: CALM1, CALM2, CALM3, RBM20, ACVRL1, ENG, HNF1A
    # Removed from prior list (not in official v3.2+): AGL, CDH1, EPCAM, LAMP2, PYGM, SCN1A
    ACMG_SF_GENES="ABCD1,ACTA2,ACTC1,ACVRL1,APC,APOB,ATP7B,BAG3,BMPR1A,BRCA1,BRCA2,BTD,CACNA1S,CALM1,CALM2,CALM3,CASQ2,COL3A1,CYP27A1,DES,DSC2,DSG2,DSP,ENG,FBN1,FLNC,GAA,GLA,HFE,HNF1A,KCNH2,KCNQ1,LDLR,LMNA,MAX,MEN1,MLH1,MSH2,MSH6,MUTYH,MYBPC3,MYH11,MYH7,MYL2,MYL3,NF2,OTC,PALB2,PCSK9,PKP2,PLN,PMS2,PRKAG2,PTEN,RB1,RBM20,RET,RPE65,RYR1,RYR2,SCN5A,SDHAF2,SDHB,SDHC,SDHD,SMAD3,SMAD4,STK11,TGFBR1,TGFBR2,TMEM127,TMEM43,TNNI3,TNNC1,TNNT2,TP53,TPM1,TRDN,TSC1,TSC2,TTN,TTR,VHL,WT1"

    # Get SYMBOL index from CSQ header dynamically
    SYMBOL_IDX=\$(bcftools view -h ${vcf} 2>/dev/null | \\
        grep '##INFO=<ID=CSQ' | grep -oP 'Format: \\K[^"]+' | \\
        tr '|' '\\n' | grep -n '^SYMBOL\$' | cut -d: -f1)
    [ -z "\$SYMBOL_IDX" ] && SYMBOL_IDX=4

    # Get CLIN_SIG index
    CLINSIG_IDX=\$(bcftools view -h ${vcf} 2>/dev/null | \\
        grep '##INFO=<ID=CSQ' | grep -oP 'Format: \\K[^"]+' | \\
        tr '|' '\\n' | grep -n '^CLIN_SIG\$' | cut -d: -f1)
    [ -z "\$CLINSIG_IDX" ] && CLINSIG_IDX=75

    GENE_PATTERN=\$(echo "\$ACMG_SF_GENES" | tr ',' '|')

    # Step 1: Extract variants in ACMG SF genes
    {
        bcftools view -h ${vcf}
        bcftools view -H ${vcf} 2>/dev/null | \\
            awk -v idx="\$SYMBOL_IDX" -v genes="\$GENE_PATTERN" '
            BEGIN { split(genes, g, "|"); for(i in g) geneset[g[i]]=1 }
            {
                n=split(\$8, info, ";");
                for(i=1; i<=n; i++) {
                    if(info[i] ~ /^CSQ=/) {
                        csq=substr(info[i], 5);
                        split(csq, transcripts, ",");
                        for(t in transcripts) {
                            split(transcripts[t], fields, "|");
                            if(fields[idx] in geneset) { print; next }
                        }
                    }
                }
            }'
    } | bgzip -c > ${prefix}_acmg_sf.vcf.gz 2>/dev/null
    tabix -f -p vcf ${prefix}_acmg_sf.vcf.gz 2>/dev/null

    # Step 2: Extract P/LP from ACMG SF genes
    {
        bcftools view -h ${prefix}_acmg_sf.vcf.gz
        bcftools view -H ${prefix}_acmg_sf.vcf.gz 2>/dev/null | \\
            awk -v cidx="\$CLINSIG_IDX" '
            {
                n=split(\$8, info, ";");
                for(i=1; i<=n; i++) {
                    if(info[i] ~ /^CSQ=/) {
                        csq=substr(info[i], 5);
                        split(csq, transcripts, ",");
                        for(t in transcripts) {
                            split(transcripts[t], fields, "|");
                            c=tolower(fields[cidx]);
                            if(c ~ /pathogenic/ && c !~ /benign/ && c !~ /conflicting/ && c !~ /uncertain/) {
                                print; next
                            }
                        }
                    }
                }
            }'
    } | bgzip -c > ${prefix}_acmg_sf_PLP.vcf.gz 2>/dev/null
    tabix -f -p vcf ${prefix}_acmg_sf_PLP.vcf.gz 2>/dev/null

    # Step 3: Generate report TSV
    SF_TOTAL=\$(bcftools view -H ${prefix}_acmg_sf.vcf.gz 2>/dev/null | wc -l || echo "0")
    SF_PLP=\$(bcftools view -H ${prefix}_acmg_sf_PLP.vcf.gz 2>/dev/null | wc -l || echo "0")

    {
        echo "# ACMG SF v3.3 Secondary Findings Report"
        echo "# Sample: ${prefix}"
        echo "# Genome Build: GRCh38"
        echo "# Date: \$(date -Iseconds)"
        echo "# Total variants in 84 genes: \$SF_TOTAL"
        echo "# Pathogenic/Likely Pathogenic: \$SF_PLP"
        echo -e "CHROM\\tPOS\\tREF\\tALT\\tGENE\\tCLINVAR\\tCONSEQUENCE"
    } > ${prefix}_acmg_sf_report.tsv

    # Extract info for report
    bcftools view -H ${prefix}_acmg_sf.vcf.gz 2>/dev/null | \\
        awk -v sidx="\$SYMBOL_IDX" -v cidx="\$CLINSIG_IDX" '{
            gene="."; clinsig="."; consequence="."
            n=split(\$8, info, ";")
            for(i=1; i<=n; i++) {
                if(info[i] ~ /^CSQ=/) {
                    sub(/.*CSQ=/, "", info[i])
                    split(info[i], transcripts, ",")
                    split(transcripts[1], fields, "|")
                    if(sidx in fields) gene=fields[sidx]
                    if(cidx in fields) clinsig=fields[cidx]
                    if(2 in fields) consequence=fields[2]
                }
            }
            print \$1"\\t"\$2"\\t"\$4"\\t"\$5"\\t"gene"\\t"clinsig"\\t"consequence
        }' >> ${prefix}_acmg_sf_report.tsv 2>/dev/null || true

    echo "ACMG SF v3.3: \$SF_TOTAL variants in 84 genes, \$SF_PLP P/LP"

    # Generate comprehensive Excel from filtered VCF (all annotations preserved)
    SF_VCF_COUNT=\$(bcftools view -H ${prefix}_acmg_sf.vcf.gz 2>/dev/null | wc -l || echo "0")
    if [ "\$SF_VCF_COUNT" -gt 0 ]; then
        python3 ${params.vcf_to_excel_script} \\
            ${prefix}_acmg_sf.vcf.gz \\
            ${prefix}_acmg_sf_report.xlsx \\
            --mode ${params.excel_mode ?: 'comprehensive'}
    else
        # Fallback: convert TSV to Excel if VCF is empty
        python3 /home/user/NGS/scripts/tsv_to_excel.py ${prefix}_acmg_sf_report.tsv ${prefix}_acmg_sf_report.xlsx || true
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_acmg_sf.vcf.gz ${prefix}_acmg_sf_PLP.vcf.gz
    echo -e "# ACMG SF v3.3 Report (stub)" > ${prefix}_acmg_sf_report.tsv
    touch ${prefix}_acmg_sf_report.xlsx

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
