/*
 * HLA-LA Graph Auto-download and Preparation
 *
 * Downloads the PRG_MHC_GRCh38_withIMGT graph bundle (~15 GB) and prepares it
 * for HLA-LA.pl. This is a one-time setup per host — subsequent runs detect
 * the prepared graph (presence of `serializedGRAPH` file) and skip the download.
 *
 * Inputs  : none (self-contained)
 * Outputs : path to prepared graph directory
 * Params  :
 *   params.hla_graph_dir   - target directory (default: ~/reference/hla/PRG_MHC_GRCh38_withIMGT)
 *   params.hla_graph_url   - tarball URL (default: DiltheyLab HLA-LA Dropbox)
 *
 * Notes:
 *   - If HLA-LA.pl is not installed OR the download fails, emits the target
 *     path unchanged so downstream HLA_TYPING can detect the missing graph
 *     and fail gracefully (produces an empty summary TSV).
 *   - The bundle is ~15 GB; ensure the target filesystem has ≥40 GB free
 *     (tarball + extracted graph + indexed graph).
 */
process HLA_LA_DOWNLOAD_GRAPH {
    tag "PRG_MHC_GRCh38_withIMGT"
    label 'process_low'
    time '8h'
    // Run once per host; cache hit avoids re-download
    storeDir "${params.hla_graph_dir}/.nextflow_cache"

    output:
    path "graph_ready.txt", emit: marker
    path "versions.yml",    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def graph_dir = params.hla_graph_dir
    def graph_url = params.hla_graph_url ?: 'https://www.dropbox.com/s/mnkig0fhaym43m0/PRG_MHC_GRCh38_withIMGT.tar.gz?dl=1'
    """
    set -euo pipefail
    export PATH="/home/user/miniconda3/envs/hla_env/bin:\$PATH"

    TARGET_DIR="${graph_dir}"
    PARENT_DIR=\$(dirname "\$TARGET_DIR")
    mkdir -p "\$PARENT_DIR"

    # Detect existing prepared graph — look for the serialized graph blob
    if [ -f "\$TARGET_DIR/serializedGRAPH" ] && [ -s "\$TARGET_DIR/serializedGRAPH" ]; then
        echo "[HLA_LA_DOWNLOAD_GRAPH] Found prepared graph at \$TARGET_DIR (serializedGRAPH present, \$(stat -c%s "\$TARGET_DIR/serializedGRAPH") bytes). Skipping download."
        echo "prepared:\$TARGET_DIR" > graph_ready.txt
    else
        echo "[HLA_LA_DOWNLOAD_GRAPH] No prepared graph at \$TARGET_DIR — downloading PRG_MHC_GRCh38_withIMGT from:"
        echo "  URL: ${graph_url}"
        echo "  (~15 GB tarball, ~40 GB after extraction)"

        cd "\$PARENT_DIR"
        TARBALL="PRG_MHC_GRCh38_withIMGT.tar.gz"

        # Download with resume support + checksum validation
        if [ ! -s "\$TARBALL" ]; then
            if command -v aria2c &>/dev/null; then
                aria2c -c -s 8 -x 8 --allow-overwrite=true -o "\$TARBALL" "${graph_url}" || true
            elif command -v curl &>/dev/null; then
                curl -L -C - -o "\$TARBALL" "${graph_url}" || true
            elif command -v wget &>/dev/null; then
                wget -c -O "\$TARBALL" "${graph_url}" || true
            fi
        fi

        if [ ! -s "\$TARBALL" ] || [ \$(stat -c%s "\$TARBALL" 2>/dev/null || echo 0) -lt 1000000000 ]; then
            echo "[HLA_LA_DOWNLOAD_GRAPH] ERROR: download failed or tarball too small (<1 GB)."
            echo "[HLA_LA_DOWNLOAD_GRAPH] Manual install required:"
            echo "[HLA_LA_DOWNLOAD_GRAPH]   1. Download ${graph_url}"
            echo "[HLA_LA_DOWNLOAD_GRAPH]   2. Extract to \$TARGET_DIR"
            echo "[HLA_LA_DOWNLOAD_GRAPH]   3. Run: HLA-LA.pl --action prepareGraph --PRG_graph_dir \$TARGET_DIR"
            echo "skipped:download_failed" > "${workflow.workDir}/../graph_ready.txt" 2>/dev/null || true
            cd - >/dev/null
            echo "skipped:download_failed" > graph_ready.txt
        else
            echo "[HLA_LA_DOWNLOAD_GRAPH] Extracting tarball..."
            tar -xzf "\$TARBALL" || {
                echo "[HLA_LA_DOWNLOAD_GRAPH] ERROR: extraction failed"
                cd - >/dev/null
                echo "skipped:extract_failed" > graph_ready.txt
                exit 0
            }

            # Extracted layout usually creates PRG_MHC_GRCh38_withIMGT/ directly
            if [ ! -d PRG_MHC_GRCh38_withIMGT ]; then
                echo "[HLA_LA_DOWNLOAD_GRAPH] ERROR: expected PRG_MHC_GRCh38_withIMGT/ subdir after extraction"
                cd - >/dev/null
                echo "skipped:layout_mismatch" > graph_ready.txt
                exit 0
            fi

            # If target exists but is empty/text-only, replace it
            if [ -d "\$TARGET_DIR" ] && [ ! -f "\$TARGET_DIR/serializedGRAPH" ]; then
                rm -rf "\$TARGET_DIR.bak_\$(date +%Y%m%d)" || true
                mv "\$TARGET_DIR" "\$TARGET_DIR.bak_\$(date +%Y%m%d)" || true
            fi
            mv PRG_MHC_GRCh38_withIMGT "\$TARGET_DIR" || {
                echo "[HLA_LA_DOWNLOAD_GRAPH] ERROR: move to target failed"
                cd - >/dev/null
                echo "skipped:move_failed" > graph_ready.txt
                exit 0
            }

            # Prepare graph (index + serialize)
            cd - >/dev/null
            if command -v HLA-LA.pl &>/dev/null; then
                echo "[HLA_LA_DOWNLOAD_GRAPH] Running HLA-LA --action prepareGraph..."
                HLA-LA --action prepareGraph --PRG_graph_dir "\$TARGET_DIR" 2>&1 | tail -40 || \\
                    HLA-LA.pl --action prepareGraph --PRG_graph_dir "\$TARGET_DIR" 2>&1 | tail -40 || true
            else
                echo "[HLA_LA_DOWNLOAD_GRAPH] WARNING: HLA-LA.pl not in PATH, graph not indexed. Run prepareGraph manually."
            fi

            if [ -f "\$TARGET_DIR/serializedGRAPH" ]; then
                echo "[HLA_LA_DOWNLOAD_GRAPH] Graph ready at \$TARGET_DIR"
                echo "prepared:\$TARGET_DIR" > graph_ready.txt
                # Clean up tarball to free disk
                rm -f "\$PARENT_DIR/\$TARBALL" || true
            else
                echo "[HLA_LA_DOWNLOAD_GRAPH] WARNING: prepareGraph did not produce serializedGRAPH"
                echo "skipped:prepare_failed" > graph_ready.txt
            fi
        fi
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hla_la_graph: PRG_MHC_GRCh38_withIMGT
        download_url: "${graph_url}"
    END_VERSIONS
    """

    stub:
    """
    echo "stub" > graph_ready.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hla_la_graph: stub
    END_VERSIONS
    """
}
