process VEP_ANNOTATE {
    tag "$meta.id"
    label 'process_high'
    label 'conda_vep'
    publishDir "${params.outdir}/annotation/vep", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path  fasta
    path  vep_cache
    path  dbnsfp
    path  dbnsfp_gene
    path  spliceai_snv
    path  spliceai_indel
    path  clinvar_vcf
    path  hgmd_vcf
    path  cadd_snv
    path  cadd_indel

    output:
    tuple val(meta), path("*_vep.vcf.gz"),     emit: vcf
    tuple val(meta), path("*_vep.vcf.gz.tbi"), emit: vcf_tbi
    tuple val(meta), path("*_vep.html"),       emit: html
    path "versions.yml",                       emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def vep_fork   = params.vep_fork ?: 12
    def buffer     = params.vep_buffer_size ?: 15000
    def preset     = params.vep_annotation_preset ?: 'STANDARD'
    def config_dir = params.vep_config_dir ?: '/home/user/NGS/config'
    """
    # Check for empty VCF input (0 variant records)
    VARIANT_COUNT=\$(bcftools view -H ${vcf} 2>/dev/null | head -1 | wc -l)
    if [ "\$VARIANT_COUNT" -eq 0 ]; then
        echo "[VEP] WARNING: Input VCF has 0 variants (quality filter may be too strict). Creating empty output."
        cp ${vcf} ${prefix}_vep.vcf.gz
        tabix -p vcf ${prefix}_vep.vcf.gz
        echo "<html><body><h1>VEP: No variants to annotate</h1><p>Input VCF contained 0 variant records.</p></body></html>" > ${prefix}_vep.html
        VEP_VER=\$(vep --help 2>&1 | grep 'ensembl-vep' | sed 's/.*: //' || echo 'unknown')
        printf '"${task.process}":\\n    vep: "%s"\\n    annotation_preset: "${preset}"\\n    note: "skipped - empty input VCF"\\n' "\$VEP_VER" > versions.yml
        exit 0
    fi

    # Symlink tabix index files (.tbi) for annotation databases
    for f in *.vcf.gz *.tsv.gz *.gz; do
        [ -f "\$f" ] || continue
        orig=\$(readlink -f "\$f")
        for ext in tbi csi; do
            if [ -f "\${orig}.\${ext}" ] && [ ! -f "\${f}.\${ext}" ]; then
                ln -sf "\${orig}.\${ext}" "\${f}.\${ext}"
            fi
        done
    done

    # Load dbNSFP fields based on annotation preset
    PRESET="${preset}"
    case "\$PRESET" in
        MINIMAL)
            VARIANT_FILE="${config_dir}/dbnsfp_variant_minimal.txt"
            GENE_FILE="${config_dir}/dbnsfp_gene_minimal.txt"
            ;;
        COMPREHENSIVE)
            VARIANT_FILE="${config_dir}/dbnsfp_variant_all_fields.txt"
            GENE_FILE="${config_dir}/dbnsfp_gene_all_fields.txt"
            ;;
        *)  # STANDARD (default)
            VARIANT_FILE="${config_dir}/dbnsfp_variant_standard.txt"
            GENE_FILE="${config_dir}/dbnsfp_gene_standard.txt"
            ;;
    esac

    # Read field lists (strip trailing newlines/whitespace)
    if [ -f "\$VARIANT_FILE" ]; then
        DBNSFP_FIELDS=\$(tr -d '\\n\\r' < "\$VARIANT_FILE" | sed 's/[[:space:]]*\$//')
    else
        echo "[WARN] dbNSFP variant field file not found: \$VARIANT_FILE, using fallback"
        DBNSFP_FIELDS="REVEL_score,CADD_phred,AlphaMissense_score,AlphaMissense_pred,clinvar_clnsig,clinvar_trait,gnomAD4.1_joint_AF,gnomAD4.1_joint_POPMAX_AF,SIFT_pred,Polyphen2_HDIV_pred,MutationTaster_pred"
    fi

    if [ -f "\$GENE_FILE" ]; then
        DBNSFP_GENE_FIELDS=\$(tr -d '\\n\\r' < "\$GENE_FILE" | sed 's/[[:space:]]*\$//')
    else
        echo "[WARN] dbNSFP gene field file not found: \$GENE_FILE, using fallback"
        DBNSFP_GENE_FIELDS="gnomAD_pLI,gnomAD_pRec,gnomAD_LOEUF,OMIM_id,Disease_description,HPO_id,HPO_name"
    fi

    echo "[VEP] Annotation preset: \$PRESET"
    echo "[VEP] dbNSFP variant fields: \$(echo \$DBNSFP_FIELDS | tr ',' '\\n' | wc -l) fields"
    echo "[VEP] dbNSFP gene fields: \$(echo \$DBNSFP_GENE_FIELDS | tr ',' '\\n' | wc -l) fields"

    # Build VEP command as bash array to handle field names with spaces/parentheses
    # Base command (core VEP --everything is always enabled)
    VEP_ARGS=(--input_file ${vcf})
    VEP_ARGS+=(--output_file ${prefix}_vep.vcf.gz)
    VEP_ARGS+=(--vcf --compress_output bgzip)
    VEP_ARGS+=(--fasta ${fasta})
    VEP_ARGS+=(--dir_cache ${vep_cache})
    VEP_ARGS+=(--cache --offline)
    VEP_ARGS+=(--assembly GRCh38)
    VEP_ARGS+=(--fork ${vep_fork})
    VEP_ARGS+=(--buffer_size ${buffer})
    VEP_ARGS+=(--everything)
    VEP_ARGS+=(--stats_file ${prefix}_vep.html)
    VEP_ARGS+=(--force_overwrite)

    # Plugin: dbNSFP (統合病原性予測・保存性・集団頻度・遺伝子制約)
    if [ "${params.vep_plugin_dbnsfp}" = "true" ]; then
        VEP_ARGS+=(--plugin "dbNSFP,${dbnsfp},\$DBNSFP_FIELDS")
        VEP_ARGS+=(--plugin "dbNSFP_gene,${dbnsfp_gene},\$DBNSFP_GENE_FIELDS")
        echo "[VEP] dbNSFP plugin: ENABLED"
    else
        echo "[VEP] dbNSFP plugin: DISABLED"
    fi

    # Plugin: SpliceAI (Illumina深層学習スプライシング予測)
    if [ "${params.vep_plugin_spliceai}" = "true" ]; then
        VEP_ARGS+=(--plugin "SpliceAI,snv=${spliceai_snv},indel=${spliceai_indel}")
        echo "[VEP] SpliceAI plugin: ENABLED"
    else
        echo "[VEP] SpliceAI plugin: DISABLED"
    fi

    # Custom: ClinVar (NCBI臨床変異データベース)
    if [ "${params.vep_plugin_clinvar}" = "true" ]; then
        VEP_ARGS+=(--custom "${clinvar_vcf},ClinVar,vcf,exact,0,CLNSIG,CLNDN,CLNREVSTAT,CLNHGVS,CLNVC,CLNDISDB,CLNSIGCONF,ALLELEID,GENEINFO")
        echo "[VEP] ClinVar custom: ENABLED"
    else
        echo "[VEP] ClinVar custom: DISABLED"
    fi

    # Custom: HGMD Pro (ヒト遺伝子変異データベース)
    if [ "${params.vep_plugin_hgmd}" = "true" ]; then
        VEP_ARGS+=(--custom "${hgmd_vcf},HGMD,vcf,exact,0,CLASS,PHEN")
        echo "[VEP] HGMD custom: ENABLED"
    else
        echo "[VEP] HGMD custom: DISABLED"
    fi

    # Custom: ToMMo 61KJPN (日本人アレル頻度 + nhomalt)
    TOMMO_VCF="${params.tommo_vcf ?: ''}"
    if [ -n "\$TOMMO_VCF" ] && [ -f "\$TOMMO_VCF" ]; then
        VEP_ARGS+=(--custom "\${TOMMO_VCF},ToMMo,vcf,exact,0,AF,AC,AN,AF_XX,AF_XY,nhomalt")
        echo "[VEP] ToMMo 61KJPN custom: ENABLED (with nhomalt)"
    else
        echo "[VEP] ToMMo 61KJPN custom: DISABLED (vcf not found)"
    fi

    # Custom: MetaDome tolerance landscape (dN/dS per codon position)
    METADOME_BED="${params.metadome_bed ?: ''}"
    if [ -n "\$METADOME_BED" ] && [ -f "\$METADOME_BED" ]; then
        VEP_ARGS+=(--custom "\${METADOME_BED},MetaDome,bed,overlap,0")
        echo "[VEP] MetaDome custom: ENABLED"
    else
        echo "[VEP] MetaDome custom: DISABLED (bed not found)"
    fi

    # Custom: OMIM latest (最新 genemap2 由来 gene→disease/MOI/MIM。dbNSFP同梱OMIMより新しい)
    #   → CSQ に OMIM_DISEASE / OMIM_MOI / OMIM_MIM / OMIM_GENE を付与 (遺伝子領域 overlap)
    OMIM_VCF="${params.omim_vcf_latest ?: ''}"
    if [ -n "\$OMIM_VCF" ] && [ -f "\$OMIM_VCF" ]; then
        [ -f "\${OMIM_VCF}.tbi" ] || tabix -p vcf "\$OMIM_VCF" 2>/dev/null || true
        VEP_ARGS+=(--custom "\${OMIM_VCF},OMIM,vcf,overlap,0,DISEASE,MOI,MIM,GENE")
        echo "[VEP] OMIM latest custom: ENABLED (\$OMIM_VCF)"
    else
        echo "[VEP] OMIM latest custom: DISABLED (omim_vcf_latest not set/found)"
    fi

    # Plugin: CADD (統合有害性スコア)
    if [ "${params.vep_plugin_cadd}" = "true" ]; then
        VEP_ARGS+=(--plugin "CADD,${cadd_snv},${cadd_indel}")
        echo "[VEP] CADD plugin: ENABLED"
    else
        echo "[VEP] CADD plugin: DISABLED"
    fi

    # Execute VEP (bash配列展開でスペース含みフィールド名を正しく処理)
    vep "\${VEP_ARGS[@]}"

    tabix -p vcf ${prefix}_vep.vcf.gz

    # Track enabled plugins
    PLUGINS_ENABLED="dbnsfp=${params.vep_plugin_dbnsfp},spliceai=${params.vep_plugin_spliceai},clinvar=${params.vep_plugin_clinvar},hgmd=${params.vep_plugin_hgmd},cadd=${params.vep_plugin_cadd}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vep: \$(vep --help 2>&1 | grep 'ensembl-vep' | sed 's/.*: //')
        annotation_preset: "${preset}"
        plugins_enabled: "\$PLUGINS_ENABLED"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_vep.vcf.gz ${prefix}_vep.vcf.gz.tbi ${prefix}_vep.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vep: stub
    END_VERSIONS
    """
}
