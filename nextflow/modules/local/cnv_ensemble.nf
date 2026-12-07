/*
 * CNV Ensemble - Consensus CNV calling from multiple callers
 *
 * 統合戦略 (ベストプラクティス):
 *   1. 全callerのCNVをパース
 *   2. ≥2 callers の 50% reciprocal overlap で consensus
 *   3. フィルタ: ≥1kb サイズ (tiny event 除外)
 *   4. 品質スコア: caller数 + サイズ + QS考慮
 *   5. 性染色体は常染色体と別マーク
 *
 * 対応caller: GATK gCNV, CNVkit, ExomeDepth, ClinCNV, Excavator2, xHMM
 */
process CNV_ENSEMBLE {
    tag "$meta.id"
    label 'process_low'
    publishDir "${params.outdir}/cnv/ensemble", mode: 'copy'

    input:
    tuple val(meta), path(cnv_vcfs)

    output:
    tuple val(meta), path("*_cnv_ensemble.bed"),         emit: bed
    tuple val(meta), path("*_cnv_ensemble.vcf.gz"),      emit: vcf
    tuple val(meta), path("*_cnv_ensemble.vcf.gz.tbi"),  emit: vcf_tbi, optional: true
    tuple val(meta), path("*_cnv_ensemble_stats.txt"),   emit: stats
    path "versions.yml",                                  emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def min_size = params.cnv_ensemble_min_size ?: 1000
    """
    python3 - <<'PYEOF'
import gzip
import os
import sys

MIN_SIZE = ${min_size}
SEX_CHROMS = {'chrX', 'chrY', 'X', 'Y'}

def parse_vcf_cnvs(vcf_path, caller_name):
    # Parse CNV calls from a VCF file.
    calls = []
    try:
        opener = gzip.open if vcf_path.endswith('.gz') else open
        with opener(vcf_path, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                cols = line.strip().split('\\t')
                if len(cols) < 8:
                    continue
                chrom = cols[0]
                pos = int(cols[1])
                info = cols[7]

                svtype = 'CNV'
                end = pos
                qs = 0
                for field in info.split(';'):
                    if field.startswith('SVTYPE='):
                        svtype = field.split('=')[1]
                    elif field.startswith('END='):
                        end = int(field.split('=')[1])

                # Parse QS from FORMAT if available
                if len(cols) >= 10:
                    try:
                        fmt = cols[8].split(':')
                        vals = cols[9].split(':')
                        sd = dict(zip(fmt, vals))
                        qs = int(sd.get('QS', sd.get('QA', '0')))
                    except:
                        pass

                # Skip PASS-filtered GATK gCNV entries
                filt = cols[6] if len(cols) > 6 else 'PASS'
                is_filtered = filt not in ('PASS', '.', '')

                if svtype in ('DEL', 'DUP', 'CNV'):
                    calls.append({
                        'chr': chrom, 'start': pos, 'end': end,
                        'type': svtype, 'caller': caller_name,
                        'qs': qs, 'filtered': is_filtered,
                        'is_sex': chrom in SEX_CHROMS
                    })
    except Exception as e:
        print(f"Warning: Could not parse {vcf_path}: {e}", file=sys.stderr)
    return calls

def reciprocal_overlap(a, b, min_ro=0.5):
    # Check if two intervals have >= min_ro reciprocal overlap.
    if a['chr'] != b['chr']:
        return False
    if a['type'] != b['type'] and a['type'] != 'CNV' and b['type'] != 'CNV':
        return False
    overlap_start = max(a['start'], b['start'])
    overlap_end = min(a['end'], b['end'])
    if overlap_start >= overlap_end:
        return False
    overlap_len = overlap_end - overlap_start
    len_a = a['end'] - a['start']
    len_b = b['end'] - b['start']
    if len_a == 0 or len_b == 0:
        return False
    ro_a = overlap_len / len_a
    ro_b = overlap_len / len_b
    return ro_a >= min_ro and ro_b >= min_ro

def parse_cns_cnvs(cns_path, caller_name='cnvkit'):
    # Parse CNVkit .call.cns (TSV) into CNV calls.
    calls = []
    try:
        with open(cns_path) as f:
            header = f.readline().strip().split('\\t')
            col = {h: i for i, h in enumerate(header)}
            for line in f:
                parts = line.strip().split('\\t')
                if len(parts) < 5:
                    continue
                try:
                    chrom = parts[col.get('chromosome', 0)]
                    start = int(parts[col.get('start', 1)])
                    end = int(parts[col.get('end', 2)])
                    cn = int(float(parts[col.get('cn', 5)]))
                    if cn == 2:
                        continue
                    svtype = 'DEL' if cn < 2 else 'DUP'
                    calls.append({
                        'chr': chrom, 'start': start, 'end': end,
                        'type': svtype, 'caller': caller_name,
                        'qs': 0, 'filtered': False,
                        'is_sex': chrom in SEX_CHROMS
                    })
                except (ValueError, IndexError):
                    continue
    except Exception as e:
        print(f"Warning: Could not parse CNS {cns_path}: {e}", file=sys.stderr)
    return calls

def parse_clincnv_tsv(tsv_path, caller_name='clincnv'):
    # Parse ClinCNV TSV output (from clincnv_results/normal/).
    # Columns: chr, start, end, CN_change, loglikelihood, no_of_regions, length_KB, potential_AF, genes, qvalue
    calls = []
    try:
        with open(tsv_path) as f:
            header = f.readline().strip().split('\\t')
            col = {h.lower().strip(): i for i, h in enumerate(header)}
            for line in f:
                parts = line.strip().split('\\t')
                if len(parts) < 4:
                    continue
                try:
                    # ClinCNV uses various column names across versions
                    chr_idx = col.get('chr', col.get('chromosome', 0))
                    start_idx = col.get('start', 1)
                    end_idx = col.get('end', 2)
                    cn_idx = col.get('cn_change', col.get('copy_number', col.get('cn', 3)))
                    chrom = parts[chr_idx]
                    start = int(parts[start_idx])
                    end = int(parts[end_idx])
                    cn_raw = parts[cn_idx].strip()
                    # CN_change: 1=DEL, 3+=DUP; or literal "deletion"/"duplication"
                    if cn_raw.lower() in ('deletion', 'del'):
                        svtype = 'DEL'
                    elif cn_raw.lower() in ('duplication', 'dup'):
                        svtype = 'DUP'
                    else:
                        cn = int(float(cn_raw))
                        if cn == 2:
                            continue
                        svtype = 'DEL' if cn < 2 else 'DUP'
                    # Quality from loglikelihood or qvalue
                    qs = 0
                    for qcol in ('loglikelihood', 'qvalue', 'scoreg'):
                        if qcol in col and col[qcol] < len(parts):
                            try:
                                qs = max(qs, int(abs(float(parts[col[qcol]]))))
                            except (ValueError, IndexError):
                                pass
                    calls.append({
                        'chr': chrom, 'start': start, 'end': end,
                        'type': svtype, 'caller': caller_name,
                        'qs': qs, 'filtered': False,
                        'is_sex': chrom in SEX_CHROMS
                    })
                except (ValueError, IndexError):
                    continue
    except Exception as e:
        print(f"Warning: Could not parse ClinCNV TSV {tsv_path}: {e}", file=sys.stderr)
    return calls

def parse_gcnv_vcf(vcf_path, caller_name='gcnv'):
    # Parse GATK gCNV VCF, skipping ALT='.' and filtered entries.
    calls = []
    try:
        opener = gzip.open if vcf_path.endswith('.gz') else open
        with opener(vcf_path, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                cols = line.strip().split('\\t')
                if len(cols) < 10:
                    continue
                alt = cols[4]
                if alt == '.' or alt == '<REF>':
                    continue
                chrom = cols[0]
                pos = int(cols[1])
                info = cols[7]

                # Check FILTER
                filt = cols[6]
                is_filtered = filt not in ('PASS', '.', '')

                svtype = 'CNV'
                end = pos
                qs = 0
                for field in info.split(';'):
                    if field.startswith('END='):
                        end = int(field.split('=')[1])
                # Parse CN and QS from FORMAT
                fmt = cols[8].split(':')
                vals = cols[9].split(':')
                sd = dict(zip(fmt, vals))
                try:
                    cn = int(sd.get('CN', '2'))
                    qs = int(sd.get('QS', sd.get('QA', '0')))
                    svtype = 'DEL' if cn < 2 else 'DUP' if cn > 2 else 'CNV'
                    if cn == 2:
                        continue
                except ValueError:
                    continue

                if '<DEL>' in alt:
                    svtype = 'DEL'
                elif '<DUP>' in alt:
                    svtype = 'DUP'

                calls.append({
                    'chr': chrom, 'start': pos, 'end': end,
                    'type': svtype, 'caller': caller_name,
                    'qs': qs, 'filtered': is_filtered,
                    'is_sex': chrom in SEX_CHROMS
                })
    except Exception as e:
        print(f"Warning: Could not parse gCNV {vcf_path}: {e}", file=sys.stderr)
    return calls

# Collect all input files
vcf_files = [f for f in os.listdir('.') if f.endswith(('.vcf.gz', '.vcf')) and 'ensemble' not in f]
cns_files = [f for f in os.listdir('.') if f.endswith('.cns')]
tsv_files = [f for f in os.listdir('.') if f.endswith('.tsv') and 'ensemble' not in f]

all_calls = []
callers_found = set()

# Parse CNVkit .cns
for cns in sorted(cns_files):
    calls = parse_cns_cnvs(cns, 'cnvkit')
    all_calls.extend(calls)
    if calls:
        callers_found.add('cnvkit')

# Parse ClinCNV TSV files (explicit match on _cnvs.tsv or *clincnv*)
for tsv in sorted(tsv_files):
    tlow = tsv.lower()
    # ClinCNV output: SAMPLE_cnvs.tsv (lowercase); avoid xhmm_cnv.tsv / exomedepth_calls.tsv
    if 'clincnv' in tlow or tlow.endswith('_cnvs.tsv'):
        calls = parse_clincnv_tsv(tsv, 'clincnv')
        all_calls.extend(calls)
        if calls:
            callers_found.add('clincnv')

# Parse VCFs
for vcf in sorted(vcf_files):
    caller = 'unknown'
    for name in ['gcnv', 'exomedepth', 'clincnv', 'excavator2', 'xhmm']:
        if name in vcf.lower():
            caller = name
            break
    if caller == 'gcnv':
        calls = parse_gcnv_vcf(vcf, caller)
    else:
        calls = parse_vcf_cnvs(vcf, caller)
    all_calls.extend(calls)
    if calls:
        callers_found.add(caller)

# Only use PASS calls for consensus (but keep all for stats)
pass_calls = [c for c in all_calls if not c.get('filtered', False)]
print(f"Found {len(all_calls)} total ({len(pass_calls)} PASS) from {len(callers_found)} callers: {callers_found}")

# ── Consensus: ≥2 callers agree ──
consensus = []
used = set()
for i, call_a in enumerate(pass_calls):
    if i in used:
        continue
    supporters = {call_a['caller']}
    merged = dict(call_a)
    max_qs = call_a['qs']
    for j, call_b in enumerate(pass_calls):
        if j <= i or j in used:
            continue
        if call_a['caller'] == call_b['caller']:
            continue
        if reciprocal_overlap(call_a, call_b):
            supporters.add(call_b['caller'])
            used.add(j)
            merged['start'] = min(merged['start'], call_b['start'])
            merged['end'] = max(merged['end'], call_b['end'])
            max_qs = max(max_qs, call_b['qs'])

    if len(supporters) >= 2:
        cnv_size = merged['end'] - merged['start']
        # ── Size filter: < MIN_SIZE は noise (tiny event除外) ──
        if cnv_size < MIN_SIZE:
            used.add(i)
            continue
        merged['callers'] = ','.join(sorted(supporters))
        merged['n_callers'] = len(supporters)
        merged['max_qs'] = max_qs
        # Quality score: caller数 × 15 + size bonus + QS bonus
        merged['quality'] = (len(supporters) * 15
                             + min(cnv_size // 10000, 50)
                             + min(max_qs // 10, 30))
        # ── 性染色体マーク ──
        merged['is_sex'] = merged['chr'] in SEX_CHROMS
        consensus.append(merged)
        used.add(i)

# ── Single-caller fallback: 1 caller のみの場合、高信頼コールを含む ──
if len(callers_found) == 1 and len(consensus) == 0 and len(pass_calls) > 0:
    print(f"INFO: Only 1 caller ({list(callers_found)[0]}) found. Applying single-caller fallback (size >= 10kb).")
    for call in pass_calls:
        cnv_size = call['end'] - call['start']
        if cnv_size < 10000:  # 10kb minimum for single-caller
            continue
        call['callers'] = call['caller']
        call['n_callers'] = 1
        call['max_qs'] = call['qs']
        # Lower quality score for single-caller
        call['quality'] = (10 + min(cnv_size // 10000, 50) + min(call['qs'] // 10, 30))
        call['is_sex'] = call['chr'] in SEX_CHROMS
        consensus.append(call)
    if consensus:
        print(f"  Single-caller fallback: {len(consensus)} high-confidence calls included")

# Separate autosomal and sex-chromosome calls
auto_calls = [c for c in consensus if not c['is_sex']]
sex_calls = [c for c in consensus if c['is_sex']]

# Sort
auto_calls.sort(key=lambda x: (x['chr'], x['start']))
sex_calls.sort(key=lambda x: (x['chr'], x['start']))
all_consensus = auto_calls + sex_calls

# Write BED output
with open("${prefix}_cnv_ensemble.bed", 'w') as bed:
    for c in all_consensus:
        sex_flag = 'SEX' if c['is_sex'] else 'AUTO'
        bed.write(f"{c['chr']}\\t{c['start']}\\t{c['end']}\\t{c['type']}\\t{c['n_callers']}\\t{c['callers']}\\t{c.get('quality', 0)}\\t{sex_flag}\\n")

# Write VCF output
with gzip.open("${prefix}_cnv_ensemble.vcf.gz", 'wt') as vcf:
    vcf.write('##fileformat=VCFv4.2\\n')
    vcf.write('##source=CNV_Ensemble_v2\\n')
    vcf.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\\n')
    vcf.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End coordinate">\\n')
    vcf.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="SV length">\\n')
    vcf.write('##INFO=<ID=CALLERS,Number=1,Type=String,Description="Supporting callers">\\n')
    vcf.write('##INFO=<ID=NCALLERS,Number=1,Type=Integer,Description="Number of supporting callers">\\n')
    vcf.write('##INFO=<ID=ENSQ,Number=1,Type=Integer,Description="Ensemble quality score">\\n')
    vcf.write('##INFO=<ID=MAXQS,Number=1,Type=Integer,Description="Maximum QS from any caller">\\n')
    vcf.write('##INFO=<ID=SEXCHR,Number=0,Type=Flag,Description="Located on sex chromosome">\\n')
    vcf.write('##ALT=<ID=DEL,Description="Deletion">\\n')
    vcf.write('##ALT=<ID=DUP,Description="Duplication">\\n')
    vcf.write('#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n')
    for i, c in enumerate(all_consensus, 1):
        svlen = c['end'] - c['start']
        qual = c.get('quality', 0)
        info = f"SVTYPE={c['type']};END={c['end']};SVLEN={svlen};CALLERS={c['callers']};NCALLERS={c['n_callers']};ENSQ={qual};MAXQS={c.get('max_qs', 0)}"
        if c.get('is_sex'):
            info += ';SEXCHR'
        vcf.write(f"{c['chr']}\\t{c['start']}\\tENS_{i}\\tN\\t<{c['type']}>\\t{qual}\\tPASS\\t{info}\\n")

# Write stats
with open("${prefix}_cnv_ensemble_stats.txt", 'w') as stats:
    stats.write(f"=== CNV Ensemble v2 ===\\n")
    stats.write(f"Total input CNV calls: {len(all_calls)} ({len(pass_calls)} PASS)\\n")
    stats.write(f"Callers found: {','.join(sorted(callers_found))}\\n")
    stats.write(f"Minimum size filter: {MIN_SIZE}bp\\n")
    stats.write(f"\\n--- Consensus (>=2 callers) ---\\n")
    stats.write(f"Total consensus CNVs: {len(all_consensus)}\\n")
    stats.write(f"  Autosomal: {len(auto_calls)}\\n")
    stats.write(f"  Sex chromosome: {len(sex_calls)}\\n")
    n_del = sum(1 for c in all_consensus if c['type'] == 'DEL')
    n_dup = sum(1 for c in all_consensus if c['type'] == 'DUP')
    stats.write(f"  DEL: {n_del}\\n")
    stats.write(f"  DUP: {n_dup}\\n")
    stats.write(f"\\n--- Per-caller stats ---\\n")
    for caller in sorted(callers_found):
        n_all = sum(1 for c in all_calls if c['caller'] == caller)
        n_pass = sum(1 for c in pass_calls if c['caller'] == caller)
        n_in_consensus = sum(1 for c in all_consensus if caller in c.get('callers', ''))
        stats.write(f"  {caller}: {n_all} total, {n_pass} PASS, {n_in_consensus} in consensus\\n")

print(f"Ensemble v2: {len(all_consensus)} consensus ({len(auto_calls)} auto + {len(sex_calls)} sex) from {len(pass_calls)} PASS calls")
PYEOF

    tabix -p vcf ${prefix}_cnv_ensemble.vcf.gz || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_ensemble: "2.0.0"
        python: \$(python3 --version 2>&1 | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "chr\\tstart\\tend\\ttype\\tn_callers\\tcallers\\tquality\\tflag" > ${prefix}_cnv_ensemble.bed
    echo '##fileformat=VCFv4.2' | bgzip > ${prefix}_cnv_ensemble.vcf.gz
    tabix -p vcf ${prefix}_cnv_ensemble.vcf.gz || true
    echo "No CNV calls" > ${prefix}_cnv_ensemble_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnv_ensemble: stub
    END_VERSIONS
    """
}
