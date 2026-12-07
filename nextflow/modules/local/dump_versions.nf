/*
 * DUMP_SOFTWARE_VERSIONS
 * Collects and deduplicates all versions.yml from subprocesses
 * into a single software_versions.yml for provenance tracking.
 */

process DUMP_SOFTWARE_VERSIONS {
    label 'process_low'

    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path versions  // collected versions.yml files

    output:
    path "software_versions.yml"    , emit: yml
    path "software_versions_mqc.yml", emit: mqc_yml
    path "versions.yml"             , emit: versions

    script:
    def nf_version = workflow.nextflow.version
    def pipeline_version = workflow.manifest.version
    """
    #!/usr/bin/env python3
    import os, glob, sys

    NL = chr(10)
    TAB = chr(9)

    all_versions = {}
    for vfile in sorted(glob.glob("*.yml") + glob.glob("*.yaml")):
        if vfile.startswith("software_versions"):
            continue
        try:
            with open(vfile) as f:
                content = f.read().strip()
            current_process = None
            for line in content.split(NL):
                line = line.rstrip()
                if not line or line.startswith("#"):
                    continue
                if not line.startswith(" ") and not line.startswith(TAB) and line.endswith(":"):
                    current_process = line.rstrip(":").strip().strip('"').strip("'")
                    if current_process not in all_versions:
                        all_versions[current_process] = {}
                elif current_process and ":" in line:
                    parts = line.strip().split(":", 1)
                    tool = parts[0].strip().strip('"').strip("'")
                    ver = parts[1].strip().strip('"').strip("'")
                    all_versions[current_process][tool] = ver
        except Exception:
            pass

    all_versions["Workflow"] = {
        "Nextflow": "${nf_version}",
        "ngs-pipeline": "${pipeline_version}",
    }

    with open("software_versions.yml", "w") as f:
        for proc in sorted(all_versions):
            f.write(proc + ":" + NL)
            for tool, ver in sorted(all_versions[proc].items()):
                f.write("  " + tool + ": '" + ver + "'" + NL)

    with open("software_versions_mqc.yml", "w") as f:
        f.write("custom_data:" + NL)
        f.write("  software_versions:" + NL)
        f.write("    id: software_versions" + NL)
        f.write("    section_name: Software Versions" + NL)
        f.write("    description: Collected from pipeline processes" + NL)
        f.write("    plot_type: html" + NL)
        f.write("    data: |" + NL)
        f.write("      <dl>" + NL)
        for proc in sorted(all_versions):
            for tool, ver in sorted(all_versions[proc].items()):
                f.write("      <dt>" + proc + ": " + tool + "</dt><dd>" + ver + "</dd>" + NL)
        f.write("      </dl>" + NL)

    with open("versions.yml", "w") as f:
        pv = ".".join(str(v) for v in sys.version_info[:3])
        f.write('"DUMP_SOFTWARE_VERSIONS":' + NL)
        f.write("  python: " + pv + NL)
    """

    stub:
    """
    touch software_versions.yml software_versions_mqc.yml
    cat <<-END_VERSIONS > versions.yml
    "DUMP_SOFTWARE_VERSIONS":
        python: stub
    END_VERSIONS
    """
}
