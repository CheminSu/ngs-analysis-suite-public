/*
 * PromoterAI: Promoter Variant Expression Impact Prediction
 *
 * Requires: NVIDIA GPU (22GB+ VRAM), PromoterAI model files
 * Predicts effect of promoter variants on gene expression (-1 to +1)
 */
process PROMOTERAI {
    tag "$meta.id"
    label 'process_gpu'
    time '4h'  // Initial JIT compile on RTX 5090 takes ~30min
    publishDir "${params.outdir}/promoterai", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path promoter_bed
    path gene_panel_tsv  // optional: panel gene list (col1=gene name)

    output:
    tuple val(meta), path("*_promoterai_scores.tsv"), emit: scores, optional: true
    tuple val(meta), path("*_promoterai_high_impact.tsv"), emit: high_impact, optional: true
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def model_dir = params.promoterai_model_dir ?: '/data/extradrive3/reference/promoterai/model/promoterAI_v1_hg38_finetune'
    def conda_env = params.promoterai_conda_env ?: 'promoterai_env'
    def threshold = params.promoterai_threshold ?: '0.2'
    """
    # 0. Filter promoter BED by panel genes (if provided)
    if [ -s "${gene_panel_tsv}" ] && [ "${gene_panel_tsv}" != "NO_FILE_PANEL" ]; then
        echo "Filtering promoter BED by panel genes..."
        cut -f1 ${gene_panel_tsv} | tail -n +2 | sort -u > panel_genes.txt
        grep -wFf panel_genes.txt ${promoter_bed} > panel_promoter.bed || true
        PROM_BED=panel_promoter.bed
        echo "Panel promoter regions: \$(wc -l < panel_promoter.bed)"
    else
        PROM_BED=${promoter_bed}
    fi

    # 1. Extract promoter region variants (using panel-filtered BED)
    bedtools intersect -a ${vcf} -b \$PROM_BED -wa -header | bgzip > ${prefix}_promoter.vcf.gz
    tabix -p vcf ${prefix}_promoter.vcf.gz

    PROM_COUNT=\$(bcftools view -H ${prefix}_promoter.vcf.gz | wc -l)
    echo "Promoter variants: \$PROM_COUNT"

    if [ "\$PROM_COUNT" -gt 0 ]; then
        # 2. Convert to PromoterAI input format
        echo -e "chrom\\tpos\\tref\\talt\\tstrand" > ${prefix}_promoterai_input.tsv
        bedtools intersect -a <(bcftools query -f '%CHROM\\t%POS0\\t%POS\\t%REF\\t%ALT\\n' ${prefix}_promoter.vcf.gz) \
            -b \$PROM_BED -wa -wb | \
            awk -F'\\t' '{print \$1"\\t"\$3"\\t"\$4"\\t"\$5"\\t"\$11}' >> ${prefix}_promoterai_input.tsv

        # 3. Run PromoterAI
        conda run -n ${conda_env} bash -c '
            export SITE_PACKAGES=\$(python -c "import site; print(site.getsitepackages()[0])")
            export CUDNN_PATH="\$SITE_PACKAGES/nvidia/cudnn"
            export LD_LIBRARY_PATH="\$CUDNN_PATH/lib:\$SITE_PACKAGES/nvidia/cublas/lib:\$SITE_PACKAGES/nvidia/cuda_runtime/lib:\$SITE_PACKAGES/nvidia/cufft/lib:\$LD_LIBRARY_PATH"
            promoterai --model_folder ${model_dir} --var_file ${prefix}_promoterai_input.tsv --fasta_file ${fasta} --input_length 20480
        ' 2>${prefix}_promoterai.log || echo "PromoterAI warning (non-fatal)"

        # 4. Rename output (PromoterAI output uses dot-separated naming)
        mv ${prefix}_promoterai_input.promoterAI_v1_hg38_finetune.tsv ${prefix}_promoterai_scores.tsv 2>/dev/null || \
        mv ${prefix}_promoterai_input_promoterAI_v1_hg38_finetune.tsv ${prefix}_promoterai_scores.tsv 2>/dev/null || true

        # 5. Filter high impact
        if [ -f "${prefix}_promoterai_scores.tsv" ]; then
            echo -e "chrom\\tpos\\tref\\talt\\tstrand\\tscore\\timpact\\tdirection" > ${prefix}_promoterai_high_impact.tsv
            awk -v t=${threshold} -F'\\t' 'NR>1{
                s=\$6; a=(s<0)?-s:s;
                if(a>=0.5) i="HIGH"; else if(a>=0.2) i="MEDIUM"; else next;
                d=(s<0)?"DOWN":"UP";
                print \$1"\\t"\$2"\\t"\$3"\\t"\$4"\\t"\$5"\\t"s"\\t"i"\\t"d
            }' ${prefix}_promoterai_scores.tsv >> ${prefix}_promoterai_high_impact.tsv
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        promoterai: "1.0"
        bedtools: \$(bedtools --version | sed 's/bedtools v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_promoterai_scores.tsv ${prefix}_promoterai_high_impact.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        promoterai: stub
    END_VERSIONS
    """
}
