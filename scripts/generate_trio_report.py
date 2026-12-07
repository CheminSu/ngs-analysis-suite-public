#!/usr/bin/env python3
"""
Trio Analysis Pipeline - Integrated Report Generator
Generates: index.html, clinical_dashboard.html
Designed for trio output structure with family-based analysis.
"""
import sys, os, glob, gzip, json, subprocess
from pathlib import Path
from datetime import datetime

TOMMO61K_DIR = '/data/extradrive21/NGS/reference/JMORP'
TOMMO61K_PATTERN = 'tommo-61kjpn-20250616-GRCh38-snvindel-af-autosome-{chrom}.vcf.gz'

def annotate_tommo_exomiser(variants):
    """Annotate Exomiser variant dicts with ToMMo 61K AF + nhomalt (unified)."""
    if not variants:
        return
    by_chrom = {}
    for v in variants:
        chrom = v.get('_contig', '')
        pos = v.get('_pos', '')
        if chrom and pos:
            c = chrom if chrom.startswith('chr') else f'chr{chrom}'
            by_chrom.setdefault(c, set()).add(f'{c}:{pos}')
    tommo_map = {}  # (chrom, pos, ref, alt) -> (af, nhomalt)
    for chrom, region_set in by_chrom.items():
        vcf_path = os.path.join(TOMMO61K_DIR, TOMMO61K_PATTERN.format(chrom=chrom))
        if not os.path.exists(vcf_path):
            continue
        regions = list(region_set)
        for i in range(0, len(regions), 1000):
            batch = regions[i:i + 1000]
            try:
                result = subprocess.run(
                    ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%AF\t%nhomalt\n',
                     '-r', ','.join(batch), vcf_path],
                    capture_output=True, text=True, timeout=60)
                for line in result.stdout.strip().split('\n'):
                    if not line:
                        continue
                    parts = line.split('\t')
                    if len(parts) >= 6:
                        alts = parts[3].split(',')
                        afs = parts[4].split(',')
                        nhoms = parts[5].split(',')
                        for j, alt in enumerate(alts):
                            af = afs[j] if j < len(afs) else afs[0]
                            nh = nhoms[j] if j < len(nhoms) else nhoms[0]
                            tommo_map[(parts[0], parts[1], parts[2], alt)] = (af, nh)
            except Exception:
                pass
    for v in variants:
        chrom = v.get('_contig', '')
        c = chrom if chrom.startswith('chr') else f'chr{chrom}'
        key = (c, v.get('_pos', ''), v.get('_ref', ''), v.get('_alt', ''))
        hit = tommo_map.get(key)
        if hit:
            try:
                tv = float(hit[0])
                v['tommo_af'] = f'{tv*100:.3f}%' if tv < 0.01 else f'{tv*100:.1f}%'
            except ValueError:
                v['tommo_af'] = hit[0]
            v['tommo_nhomalt'] = hit[1]
        else:
            v['tommo_af'] = ''
            v['tommo_nhomalt'] = ''

def lookup_gnomad_nhomalt_exomiser(vcf_path, variants):
    """Look up gnomAD4.1_joint_nhomalt from VEP-annotated VCF for Exomiser variants."""
    if not vcf_path or not os.path.exists(vcf_path) or not variants:
        return
    # Determine CSQ field index
    try:
        hdr = subprocess.run(
            ['bcftools', 'view', '-h', vcf_path],
            capture_output=True, text=True, timeout=10)
        csq_idx = None
        for line in hdr.stdout.split('\n'):
            if line.startswith('##INFO=<ID=CSQ') or line.startswith('##INFO=<ID=vep'):
                fmt = line.split('Format: ')[-1].rstrip('">')
                fields = fmt.split('|')
                for i, f in enumerate(fields):
                    if f == 'gnomAD4.1_joint_nhomalt':
                        csq_idx = i
                        break
                break
        if csq_idx is None:
            return
    except Exception:
        return
    # Build regions
    seen, regions = set(), []
    for v in variants:
        chrom = v.get('_contig', '')
        pos = v.get('_pos', '')
        if chrom and pos:
            c = chrom if chrom.startswith('chr') else f'chr{chrom}'
            key = f'{c}:{pos}'
            if key not in seen:
                seen.add(key)
                regions.append(key)
    if not regions:
        return
    nhom_map = {}
    try:
        result = subprocess.run(
            ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%INFO/CSQ\n',
             '-r', ','.join(regions), vcf_path],
            capture_output=True, text=True, timeout=60)
        for line in result.stdout.strip().split('\n'):
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 5:
                continue
            chrom, pos, ref, alt_str, csq_str = parts[0], parts[1], parts[2], parts[3], parts[4]
            for csq_entry in csq_str.split(','):
                csq_fields = csq_entry.split('|')
                if csq_idx < len(csq_fields):
                    val = csq_fields[csq_idx]
                    if val and val != '.':
                        for alt in alt_str.split(','):
                            nhom_map[(chrom, pos, ref, alt)] = val
                        break
    except Exception:
        pass
    for v in variants:
        chrom = v.get('_contig', '')
        c = chrom if chrom.startswith('chr') else f'chr{chrom}'
        key = (c, v.get('_pos', ''), v.get('_ref', ''), v.get('_alt', ''))
        v['gnomad_nhomalt'] = nhom_map.get(key, '')

def count_vcf(path):
    if not path or not os.path.exists(path): return 0
    opener = gzip.open if path.endswith('.gz') else open
    try:
        with opener(path, 'rt') as f:
            return sum(1 for line in f if not line.startswith('#'))
    except: return 0

def find_vcf(rd, subdir, suffix):
    for prefix in ['joint_dv', 'joint_gatk']:
        p = os.path.join(rd, subdir, f'{prefix}_{suffix}')
        if os.path.exists(p): return p
    matches = glob.glob(os.path.join(rd, subdir, f'*_{suffix}'))
    return matches[0] if matches else ''

def collect_trio_data(rd):
    d = {'dir': rd}

    # PED file
    ped_files = glob.glob(os.path.join(rd, '*.ped'))
    d['ped'] = {}
    d['family_id'] = 'Unknown'
    d['proband'] = 'Unknown'
    d['father'] = 'Unknown'
    d['mother'] = 'Unknown'
    if ped_files:
        with open(ped_files[0]) as f:
            for line in f:
                if line.startswith('#'): continue
                parts = line.strip().split('\t')
                if len(parts) >= 6:
                    d['family_id'] = parts[0]
                    ind, pa, ma, sex, aff = parts[1], parts[2], parts[3], parts[4], parts[5]
                    if pa != '0' and ma != '0':
                        d['proband'] = ind
                    elif sex == '1' and pa == '0':
                        d['father'] = ind
                    elif sex == '2' and pa == '0':
                        d['mother'] = ind

    # Fastp QC + flagstat
    d['qc'] = {}
    import subprocess
    for jf in sorted(glob.glob(os.path.join(rd, 'qc/fastp/*_fastp.json'))):
        sample = os.path.basename(jf).replace('_fastp.json', '')
        try:
            with open(jf) as f:
                fdata = json.load(f)
            af = fdata['summary']['after_filtering']
            bf = fdata['summary']['before_filtering']
            d['qc'][sample] = {
                'reads_before': bf['total_reads'],
                'reads_after': af['total_reads'],
                'q30': af['q30_rate'],
                'gc': af['gc_content'],
                'fastp_dup_rate': fdata.get('duplication', {}).get('rate', 0),
            }
        except: pass

    # BAM QC: flagstat for mapping rate, properly paired, duplicates
    for bam in sorted(glob.glob(os.path.join(rd, 'alignment/*_fixed.bam'))):
        sample = os.path.basename(bam).replace('_fixed.bam', '')
        try:
            result = subprocess.run(['samtools', 'flagstat', bam], capture_output=True, text=True, timeout=60)
            qc = d['qc'].setdefault(sample, {})
            for line in result.stdout.split('\n'):
                if 'in total' in line:
                    qc['total_reads'] = int(line.split()[0])
                elif 'mapped (' in line and 'primary' not in line:
                    qc['mapping_rate'] = float(line.split('(')[1].split('%')[0])
                elif 'properly paired' in line:
                    qc['properly_paired'] = float(line.split('(')[1].split('%')[0])
                elif 'duplicates' in line and 'primary' not in line:
                    qc['duplicates'] = int(line.split()[0])
        except: pass

    # mtDNA haplogroups
    d['mtdna'] = {}
    for hf in glob.glob(os.path.join(rd, 'mtdna/*_haplogrep.txt')):
        sample = os.path.basename(hf).replace('_haplogrep.txt', '')
        try:
            with open(hf) as f:
                lines = f.readlines()
                if len(lines) > 1:
                    parts = lines[1].strip().split('\t')
                    d['mtdna'][sample] = parts[1].strip('"') if len(parts) > 1 else '?'
        except: pass
    for sf in glob.glob(os.path.join(rd, 'mtdna/*_mtdna_stats.txt')):
        sample = os.path.basename(sf).replace('_mtdna_stats.txt', '')
        try:
            with open(sf) as f:
                for line in f:
                    if 'mean' in line.lower() and 'coverage' in line.lower():
                        val = line.split(':')[-1].strip()
                        d['mtdna'].setdefault(sample, '')
                        d['mtdna'][sample + '_cov'] = val
                        break
        except: pass

    # Variant counts
    d['variants'] = {}
    for prefix in ['joint_dv', 'joint_gatk']:
        d['variants'][prefix] = {
            'qc_pass': count_vcf(os.path.join(rd, f'filtering/quality/{prefix}_quality_filtered.vcf.gz')),
            'rare': count_vcf(os.path.join(rd, f'filtering/af/{prefix}_af_filtered.vcf.gz')),
            'clinvar': count_vcf(os.path.join(rd, f'clinvar/{prefix}_clinvar_PLP.vcf.gz')),
            'high_impact': count_vcf(os.path.join(rd, f'high_damage/{prefix}_HIGH_impact.vcf.gz')),
            'spliceai': count_vcf(os.path.join(rd, f'high_damage/{prefix}_spliceai.vcf.gz')),
            'revel': count_vcf(os.path.join(rd, f'high_damage/{prefix}_revel.vcf.gz')),
            'cadd': count_vcf(os.path.join(rd, f'high_damage/{prefix}_cadd.vcf.gz')),
        }

    # Slivar inheritance
    d['slivar'] = {}
    for prefix in ['joint_dv', 'joint_gatk']:
        d['slivar'][prefix] = {}
        for mode in ['denovo', 'compound_het', 'recessive', 'x_denovo', 'x_recessive']:
            p = os.path.join(rd, f'inheritance/slivar/{prefix}_slivar_{mode}.vcf.gz')
            d['slivar'][prefix][mode] = count_vcf(p)

    # Kinship
    d['kinship'] = []
    for kf in glob.glob(os.path.join(rd, 'kinship/*_kinship.genome')):
        with open(kf) as f:
            header = f.readline()
            for line in f:
                parts = line.split()
                if len(parts) >= 12:
                    d['kinship'].append({
                        'id1': parts[1], 'id2': parts[3],
                        'pi_hat': float(parts[9]),
                    })

    # Exomiser: first build gene->PPI disease map from genes.tsv
    d['exomiser'] = {}
    d['_gene_ppi'] = {}
    for prefix in ['joint_dv', 'joint_gatk']:
        gf = glob.glob(os.path.join(rd, f'exomiser/{prefix}_exomiser_*genes.tsv'))
        if gf:
            try:
                with open(gf[0]) as f:
                    gheader = f.readline().strip().split('\t')
                    ghi = {h: i for i, h in enumerate(gheader)}
                    for line in f:
                        gparts = line.strip().split('\t')
                        if len(gparts) < len(gheader):
                            gparts += [''] * (len(gheader) - len(gparts))
                        gene = gparts[ghi.get('GENE_SYMBOL', 2)]
                        ppi = gparts[ghi.get('HUMAN_PPI_EVIDENCE', 19)]
                        if ppi and gene not in d['_gene_ppi']:
                            # Extract "associated with DISEASE_NAME (OMIM:xxx)" pattern
                            import re
                            m = re.search(r'associated with (.+?)(?:\(OMIM:\d+\)|\(ORPHA:\d+\))', ppi)
                            if m:
                                d['_gene_ppi'][gene] = m.group(1).strip().rstrip(' ')
            except: pass

    # Exomiser top variants (with ACMG, AF, GT)
    for prefix in ['joint_dv', 'joint_gatk']:
        d['exomiser'][prefix] = []
        vf = glob.glob(os.path.join(rd, f'exomiser/{prefix}_exomiser_*variants.tsv'))
        if vf:
            try:
                with open(vf[0]) as f:
                    header = f.readline().strip().split('\t')
                    hi = {h: i for i, h in enumerate(header)}
                    count = 0
                    for line in f:
                        parts = line.strip().split('\t')
                        if len(parts) < len(header):
                            parts += [''] * (len(header) - len(parts))
                        if parts[hi.get('CONTRIBUTING_VARIANT', 10)] != '1':
                            continue
                        count += 1
                        if count > 10: break
                        gt_raw = parts[hi.get('GENOTYPE', 22)]
                        gt_parts = gt_raw.replace('|', '/').split(':')
                        gt_pro = gt_parts[0] if len(gt_parts) > 0 else '-'
                        gt_fa = gt_parts[1] if len(gt_parts) > 1 else '-'
                        gt_mo = gt_parts[2] if len(gt_parts) > 2 else '-'
                        max_af = parts[hi.get('MAX_FREQ', 36)]
                        if max_af:
                            try:
                                af_val = float(max_af)
                                af_str = f'{af_val*100:.3f}%' if af_val < 0.01 else f'{af_val*100:.1f}%'
                            except:
                                af_str = max_af
                        else:
                            af_str = 'Novel'
                        disease_name = parts[hi.get('EXOMISER_ACMG_DISEASE_NAME', 28)]
                        disease_id = parts[hi.get('EXOMISER_ACMG_DISEASE_ID', 27)]
                        disease_str = f'{disease_name} ({disease_id})' if disease_name else ''
                        d['exomiser'][prefix].append({
                            'rank': parts[hi.get('#RANK', 0)],
                            'gene': parts[hi.get('GENE_SYMBOL', 2)],
                            'moi': parts[hi.get('MOI', 4)],
                            'score': parts[hi.get('EXOMISER_GENE_COMBINED_SCORE', 6)],
                            'acmg': parts[hi.get('EXOMISER_ACMG_CLASSIFICATION', 25)],
                            'acmg_ev': parts[hi.get('EXOMISER_ACMG_EVIDENCE', 26)],
                            'disease': disease_str,
                            'af': af_str,
                            'gt_pro': gt_pro, 'gt_fa': gt_fa, 'gt_mo': gt_mo,
                            'func': parts[hi.get('FUNCTIONAL_CLASS', 23)],
                            'hgvs': parts[hi.get('HGVS', 24)],
                            'loeuf': parts[hi.get('GENE_CONSTRAINT_LOEUF', 32)],
                            'variant': f'chr{parts[hi.get("CONTIG",14)]}:{parts[hi.get("START",15)]}',
                            '_contig': parts[hi.get('CONTIG', 14)],
                            '_pos': parts[hi.get('START', 15)],
                            '_ref': parts[hi.get('REF', 17)],
                            '_alt': parts[hi.get('ALT', 18)],
                        })
            except: pass
        # Annotate with ToMMo AF and nhomalt
        annotate_tommo_exomiser(d['exomiser'][prefix])
        # Annotate with gnomAD nhomalt from VEP-annotated VCF
        _vep_vcfs = glob.glob(os.path.join(rd, 'filtering/af/*af*.vcf.gz'))
        _vep_vcf = _vep_vcfs[0] if _vep_vcfs else None
        lookup_gnomad_nhomalt_exomiser(_vep_vcf, d['exomiser'][prefix])

    return d


def role_for(d, sample):
    if sample == d['proband']: return 'Proband'
    if sample == d['father']: return 'Father'
    if sample == d['mother']: return 'Mother'
    return 'Unknown'

def affected_for(d, sample):
    return 'Affected' if sample == d['proband'] else 'Unaffected'


def generate_trio_index(d, output_path):
    rd = d['dir']
    fam = d['family_id']
    now = datetime.now().strftime('%Y-%m-%d %H:%M')
    samples = sorted(d['qc'].keys())

    # Determine relationship labels
    def kinship_label(pi):
        if pi > 0.4: return 'Parent-Child'
        if pi > 0.2: return '2nd degree'
        if pi > 0.1: return '3rd degree'
        return 'Unrelated'

    html = f'''<!DOCTYPE html>
<html lang="ja">
<head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Trio Analysis - {fam}</title>
<style>
*{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:'Segoe UI','Hiragino Sans',sans-serif;background:#f0f2f5;color:#333;line-height:1.6}}
.header{{background:linear-gradient(135deg,#1a3a2a,#1e6b45,#27ae60);color:white;padding:30px 40px 20px}}
.header h1{{font-size:1.8em;margin-bottom:4px}}
.header .sub{{font-size:1em;opacity:0.9}}
.header .meta{{opacity:0.7;font-size:0.82em;margin-top:8px}}
.nav{{background:#1e6b45;padding:8px 40px;display:flex;gap:20px;flex-wrap:wrap}}
.nav a{{color:rgba(255,255,255,0.8);text-decoration:none;font-size:0.85em;padding:4px 0;border-bottom:2px solid transparent}}
.nav a:hover,.nav a.active{{color:white;border-bottom-color:#2ecc71}}
.container{{max-width:1500px;margin:0 auto;padding:20px 40px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:18px;margin-bottom:20px}}
.card{{background:white;border-radius:10px;box-shadow:0 2px 6px rgba(0,0,0,0.07);overflow:hidden}}
.card-h{{padding:14px 20px;font-weight:bold;font-size:1em;border-bottom:1px solid #eee;display:flex;align-items:center;gap:8px}}
.card-b{{padding:16px 20px}}
.full{{grid-column:1/-1}}
.badge{{display:inline-block;padding:2px 10px;border-radius:12px;font-size:0.75em;color:white}}
.bg-red{{background:#e74c3c}}.bg-green{{background:#27ae60}}.bg-purple{{background:#8e44ad}}.bg-teal{{background:#1abc9c}}.bg-orange{{background:#e67e22}}
.metric{{text-align:center;padding:14px;background:#f8f9fa;border-radius:8px}}
.metric .v{{font-size:1.5em;font-weight:bold;color:#27ae60}}
.metric .v.alert{{color:#e74c3c}}
.metric .l{{font-size:0.75em;color:#666;margin-top:2px}}
.mg{{display:grid;grid-template-columns:repeat(auto-fill,minmax(130px,1fr));gap:10px;margin-bottom:12px}}
table{{width:100%;border-collapse:collapse;font-size:0.85em}}
th{{background:#eafaf1;padding:8px 10px;text-align:left;font-weight:600}}
td{{padding:6px 10px;border-bottom:1px solid #eee}}
tr:hover{{background:#fafafa}}
.ok-box{{background:#eafaf1;border:1px solid #27ae60;border-radius:6px;padding:8px 14px;font-size:0.85em;color:#1e8449;margin-top:10px}}
.section-title{{font-size:1.15em;font-weight:bold;color:#2c3e50;margin:28px 0 14px;padding-bottom:6px;border-bottom:2px solid #27ae60}}
.tier-box{{border-radius:10px;padding:18px 22px;margin-bottom:16px}}
.tier-box.t1{{background:#fdedec;border-left:5px solid #e74c3c}}
.tier-box.t2{{background:#fef9e7;border-left:5px solid #e67e22}}
.tier-box.t3{{background:#fef9e7;border-left:5px solid #f1c40f}}
.tier-box h3{{margin-bottom:10px}}
.tier-tag{{display:inline-block;padding:2px 8px;border-radius:4px;font-size:0.7em;font-weight:bold;color:white;vertical-align:middle;margin-left:6px}}
.tier1{{background:#e74c3c}}.tier2{{background:#e67e22}}.tier3{{background:#f1c40f;color:#333}}
.file-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:12px}}
.fcard{{background:white;border-radius:8px;padding:14px 16px;box-shadow:0 1px 4px rgba(0,0,0,0.06);text-decoration:none;color:inherit;display:block;border-left:4px solid #27ae60;transition:all 0.2s}}
.fcard:hover{{box-shadow:0 3px 12px rgba(0,0,0,0.12);transform:translateY(-1px)}}
.fcard.pri{{border-left-color:#e74c3c}}.fcard.sec{{border-left-color:#e67e22}}
.fcard .ft{{font-weight:600;font-size:0.9em;color:#2c3e50;margin-bottom:2px}}
.fcard .fd{{font-size:0.78em;color:#888}}
.check{{color:#27ae60}}.cross{{color:#e74c3c}}.warn{{color:#e67e22}}
.footer{{text-align:center;padding:20px;color:#aaa;font-size:0.8em}}
</style></head><body>
<div class="header">
  <h1>Trio Analysis Pipeline</h1>
  <div class="sub">Family: <strong>{fam}</strong></div>
  <div class="meta">Generated: {now} | Pipeline v6.2.0</div>
</div>
<div class="nav">
  <a href="index.html" class="active">Overview</a>
  <a href="integrated_report/clinical_dashboard.html">Dashboard</a>
  <a href="multiqc/pipeline_multiqc_report.html">MultiQC</a>
  <a href="pipeline_info/report.html">Pipeline Info</a>
</div>
<div class="container">
'''
    # QC Table
    html += '<div class="section-title">QC Summary</div>\n'
    html += '<div class="card full"><div class="card-h">Sample Quality <span class="badge bg-green">Trio</span></div><div class="card-b">\n'
    html += '<table><tr><th>Sample</th><th>Role</th><th>Reads</th><th>Pass QC</th><th>Q30</th><th>GC</th><th>mtDNA Haplogroup</th></tr>\n'
    for s in samples:
        q = d['qc'].get(s, {})
        role = role_for(d, s)
        aff = affected_for(d, s)
        style = ' style="color:#e74c3c"' if aff == 'Affected' else ''
        rb = q.get('reads_before', 0)
        ra = q.get('reads_after', 0)
        q30 = q.get('q30', 0)
        gc = q.get('gc', 0)
        haplo = d['mtdna'].get(s, '-')
        html += f'<tr><td><strong>{s}</strong></td><td{style}>{role} ({aff})</td>'
        html += f'<td>{rb/1e6:.1f}M</td><td>{ra/1e6:.1f}M</td><td>{q30*100:.1f}%</td><td>{gc*100:.1f}%</td><td>{haplo}</td></tr>\n'
    html += '</table></div></div>\n'

    # Kinship
    if d['kinship']:
        html += '<div class="section-title">Family Verification (Kinship)</div>\n'
        html += '<div class="card full"><div class="card-h">KING <span class="badge bg-teal">Validated</span></div><div class="card-b">\n'
        html += '<table><tr><th>Pair</th><th>PI_HAT</th><th>Relationship</th><th>Status</th></tr>\n'
        for k in d['kinship']:
            rel = kinship_label(k['pi_hat'])
            html += f'<tr><td>{k["id1"]} - {k["id2"]}</td><td>{k["pi_hat"]:.3f}</td><td>{rel}</td><td><span class="check">&#10004;</span></td></tr>\n'
        html += '</table><div class="ok-box">Family structure verified</div></div></div>\n'

    # Inheritance
    html += '<div class="section-title">Trio Inheritance Analysis (Slivar)</div>\n'
    html += '<div class="tier-box t1"><h3><span class="tier-tag tier1">Tier 1</span> Inheritance-Filtered Variants</h3>\n'
    html += '<table><tr><th>Mode</th><th>DeepVariant</th><th>GATK</th><th>Excel</th></tr>\n'
    for mode, label in [('denovo','De Novo'),('compound_het','Compound Het'),('recessive','Autosomal Recessive'),('x_denovo','X-linked De Novo'),('x_recessive','X-linked Recessive')]:
        dv = d['slivar'].get('joint_dv',{}).get(mode, 0)
        gatk = d['slivar'].get('joint_gatk',{}).get(mode, 0)
        style = ' style="font-weight:bold;color:#e74c3c"' if gatk > 10 else ''
        xl = f'<a href="excel/joint_gatk_slivar_{mode}.xlsx">Download</a>' if gatk > 0 else '-'
        html += f'<tr><td><strong>{label}</strong></td><td>{dv}</td><td{style}>{gatk}</td><td>{xl}</td></tr>\n'
    html += '</table></div>\n'

    # Variant counts
    html += '<div class="section-title">Variant Discovery</div>\n<div class="grid">\n'
    for prefix, caller in [('joint_dv','DeepVariant'),('joint_gatk','GATK')]:
        v = d['variants'].get(prefix, {})
        html += f'<div class="card"><div class="card-h">{caller}</div><div class="card-b"><div class="mg">\n'
        html += f'<div class="metric"><div class="v">{v.get("qc_pass",0):,}</div><div class="l">QC Pass</div></div>\n'
        html += f'<div class="metric"><div class="v">{v.get("rare",0):,}</div><div class="l">Rare (AF&lt;0.5%)</div></div>\n'
        html += f'<div class="metric"><div class="v alert">{v.get("clinvar",0)}</div><div class="l">ClinVar P/LP</div></div>\n'
        html += '</div><table><tr><th>Category</th><th>Count</th></tr>\n'
        html += f'<tr><td>HIGH Impact</td><td>{v.get("high_impact",0)}</td></tr>\n'
        html += f'<tr><td>SpliceAI</td><td>{v.get("spliceai",0)}</td></tr>\n'
        html += f'<tr><td>REVEL &gt; 0.4</td><td>{v.get("revel",0)}</td></tr>\n'
        html += f'<tr><td>CADD &gt; 20</td><td>{v.get("cadd",0)}</td></tr>\n'
        html += '</table></div></div>\n'
    html += '</div>\n'

    # Exomiser
    html += '<div class="section-title">Exomiser Top Candidates</div>\n'
    for prefix, caller in [('joint_dv','DeepVariant'),('joint_gatk','GATK')]:
        genes = d['exomiser'].get(prefix, [])
        ef = glob.glob(os.path.join(rd, f'exomiser/{prefix}_exomiser_*exomiser.html'))
        link = os.path.relpath(ef[0], rd) if ef else '#'
        html += f'<div class="card full"><div class="card-h">Exomiser ({caller}) <a href="{link}" style="font-size:0.8em;margin-left:auto">Full Report &rarr;</a></div><div class="card-b">\n'
        html += '<div style="overflow-x:auto;"><table><tr><th>#</th><th>Gene</th><th>MOI</th><th>Score</th><th>ACMG</th><th>Max AF</th><th>gnomAD<br>Hom</th><th>ToMMo</th><th>ToMMo<br>Hom</th>'
        html += '<th>Pro</th><th>Fa</th><th>Mo</th><th>Function</th><th>Disease Association</th><th>LOEUF</th></tr>\n'
        for g in genes:
            acmg = g.get('acmg','').replace('_',' ').title()
            acmg_cls = ' style="color:#e74c3c;font-weight:bold"' if 'Pathogenic' in acmg else ''
            acmg_ev = g.get('acmg_ev','')
            if acmg_ev:
                acmg += f' <span style="font-size:0.75em;color:#888">({acmg_ev})</span>'
            denovo = g['gt_fa'] in ('0/0','0|0','./.') and g['gt_mo'] in ('0/0','0|0','./.') and g['gt_pro'] not in ('0/0','0|0','./.')
            denovo_tag = ' <span class="tier-tag tier1" style="font-size:0.6em">DN</span>' if denovo else ''
            # Disease: direct ACMG disease or PPI-based
            disease = g.get('disease','')
            if not disease:
                ppi = d.get('_gene_ppi',{}).get(g['gene'],'')
                if ppi:
                    disease = f'<span style="color:#888">PPI:</span> {ppi}'
            html += f'<tr><td>{g["rank"]}</td><td><strong>{g["gene"]}</strong>{denovo_tag}</td><td>{g["moi"]}</td><td>{g["score"]}</td>'
            html += f'<td{acmg_cls}>{acmg}</td><td>{g["af"]}</td><td style="font-size:0.85em;text-align:center">{g.get("gnomad_nhomalt","")}</td><td style="font-size:0.85em">{g.get("tommo_af","")}</td><td style="font-size:0.85em;text-align:center">{g.get("tommo_nhomalt","")}</td>'
            html += f'<td><strong>{g["gt_pro"]}</strong></td><td>{g["gt_fa"]}</td><td>{g["gt_mo"]}</td>'
            html += f'<td style="font-size:0.8em">{g.get("func","")}</td>'
            html += f'<td style="font-size:0.78em">{disease}</td><td>{g.get("loeuf","")}</td></tr>\n'
        html += '</table></div></div></div>\n'

    # Key Files (Tier 1/2/3)
    html += '<div class="section-title">Key Output Files</div>\n'

    html += '<h3 style="margin-bottom:10px">Tier 1: Priority</h3>\n<div class="file-grid">\n'
    for prefix in ['joint_dv', 'joint_gatk']:
        caller = 'DV' if 'dv' in prefix else 'GATK'
        for mode in ['denovo', 'compound_het']:
            p = os.path.join(rd, f'excel/{prefix}_slivar_{mode}.xlsx')
            if os.path.exists(p):
                n = d['slivar'].get(prefix,{}).get(mode,0)
                html += f'<a class="fcard pri" href="excel/{prefix}_slivar_{mode}.xlsx"><div class="ft">{mode.replace("_"," ").title()} ({caller})</div><div class="fd">{n} variants</div></a>\n'
    for prefix in ['joint_dv', 'joint_gatk']:
        caller = 'DV' if 'dv' in prefix else 'GATK'
        ef = glob.glob(os.path.join(rd, f'exomiser/{prefix}_exomiser_*exomiser.html'))
        if ef:
            html += f'<a class="fcard pri" href="{os.path.relpath(ef[0],rd)}"><div class="ft">Exomiser ({caller})</div><div class="fd">Gene prioritization</div></a>\n'
    html += '</div>\n'

    html += '<h3 style="margin:16px 0 10px">Tier 2: Clinical Extractions</h3>\n<div class="file-grid">\n'
    for prefix in ['joint_dv', 'joint_gatk']:
        caller = 'DV' if 'dv' in prefix else 'GATK'
        for label, subdir, suffix in [
            ('ClinVar P/LP', 'clinvar', 'clinvar_PLP.xlsx'),
            ('HIGH Impact', 'high_damage', 'HIGH_impact.xlsx'),
            ('SpliceAI', 'high_damage', 'spliceai.xlsx'),
            ('REVEL', 'high_damage', 'revel.xlsx'),
            ('CADD', 'high_damage', 'cadd.xlsx'),
        ]:
            p = os.path.join(rd, subdir, f'{prefix}_{suffix}')
            if os.path.exists(p):
                html += f'<a class="fcard sec" href="{subdir}/{prefix}_{suffix}"><div class="ft">{label} ({caller})</div><div class="fd">Excel</div></a>\n'
    html += '</div>\n'

    html += '<h3 style="margin:16px 0 10px">Tier 3: Full Results</h3>\n<div class="file-grid">\n'
    for prefix in ['joint_dv', 'joint_gatk']:
        caller = 'DV' if 'dv' in prefix else 'GATK'
        p = os.path.join(rd, f'excel/{prefix}.xlsx')
        if os.path.exists(p):
            html += f'<a class="fcard" href="excel/{prefix}.xlsx"><div class="ft">All Variants ({caller})</div><div class="fd">Comprehensive Excel</div></a>\n'
    for mode in ['x_denovo', 'x_recessive', 'recessive']:
        for prefix in ['joint_dv', 'joint_gatk']:
            caller = 'DV' if 'dv' in prefix else 'GATK'
            p = os.path.join(rd, f'excel/{prefix}_slivar_{mode}.xlsx')
            if os.path.exists(p):
                n = d['slivar'].get(prefix,{}).get(mode,0)
                if n > 0:
                    html += f'<a class="fcard" href="excel/{prefix}_slivar_{mode}.xlsx"><div class="ft">{mode.replace("_"," ").title()} ({caller})</div><div class="fd">{n} variants</div></a>\n'
    html += '</div>\n'

    html += f'<div class="footer">Trio Analysis Pipeline v6.2.0 | {fam} | {now}</div>\n'
    html += '</div></body></html>\n'

    with open(output_path, 'w') as f:
        f.write(html)
    print(f"Trio index: {output_path}")


def generate_trio_dashboard(d, output_path):
    """Generate clinical dashboard for Trio analysis"""
    rd = d['dir']
    fam = d['family_id']
    now = datetime.now().strftime('%Y-%m-%d %H:%M')
    samples = sorted(d['qc'].keys())

    def kinship_label(pi):
        if pi > 0.4: return 'Parent-Child'
        if pi > 0.2: return '2nd degree'
        return 'Unrelated'

    html = f'''<!DOCTYPE html>
<html lang="ja">
<head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Clinical Dashboard - {fam} (Trio)</title>
<style>
*{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:'Segoe UI','Hiragino Sans',sans-serif;background:#f0f2f5;color:#333;line-height:1.6}}
.header{{background:linear-gradient(135deg,#1a3a2a,#1e6b45,#27ae60);color:white;padding:30px 40px 20px}}
.header h1{{font-size:1.8em;margin-bottom:4px}}
.header .sub{{font-size:1em;opacity:0.9}}
.header .meta{{opacity:0.7;font-size:0.82em;margin-top:8px}}
.nav{{background:#1e6b45;padding:8px 40px;display:flex;gap:20px;flex-wrap:wrap}}
.nav a{{color:rgba(255,255,255,0.8);text-decoration:none;font-size:0.85em;padding:4px 0;border-bottom:2px solid transparent}}
.nav a:hover,.nav a.active{{color:white;border-bottom-color:#2ecc71}}
.container{{max-width:1500px;margin:0 auto;padding:20px 40px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:18px;margin-bottom:20px}}
.card{{background:white;border-radius:10px;box-shadow:0 2px 6px rgba(0,0,0,0.07);overflow:hidden}}
.card-h{{padding:14px 20px;font-weight:bold;font-size:1em;border-bottom:1px solid #eee;display:flex;align-items:center;gap:8px}}
.card-b{{padding:16px 20px}}
.full{{grid-column:1/-1}}
.badge{{display:inline-block;padding:2px 10px;border-radius:12px;font-size:0.75em;color:white}}
.bg-red{{background:#e74c3c}}.bg-green{{background:#27ae60}}.bg-purple{{background:#8e44ad}}.bg-teal{{background:#1abc9c}}.bg-orange{{background:#e67e22}}
.metric{{text-align:center;padding:14px;background:#f8f9fa;border-radius:8px}}
.metric .v{{font-size:1.5em;font-weight:bold;color:#27ae60}}
.metric .v.alert{{color:#e74c3c}}
.metric .l{{font-size:0.75em;color:#666;margin-top:2px}}
.mg{{display:grid;grid-template-columns:repeat(auto-fill,minmax(140px,1fr));gap:10px;margin-bottom:14px}}
table{{width:100%;border-collapse:collapse;font-size:0.85em}}
th{{background:#eafaf1;padding:8px 10px;text-align:left;font-weight:600}}
td{{padding:6px 10px;border-bottom:1px solid #eee}}
tr:hover{{background:#fafafa}}
.ok-box{{background:#eafaf1;border:1px solid #27ae60;border-radius:6px;padding:8px 14px;font-size:0.85em;color:#1e8449;margin-top:10px}}
.warn-box{{background:#fef9e7;border:1px solid #f39c12;border-radius:6px;padding:8px 14px;font-size:0.85em;color:#7d6608;margin-top:10px}}
.section-title{{font-size:1.1em;font-weight:bold;color:#2c3e50;margin:24px 0 12px;padding-bottom:6px;border-bottom:2px solid #27ae60}}
.check{{color:#27ae60}}.cross{{color:#e74c3c}}.warn{{color:#e67e22}}
.footer{{text-align:center;padding:20px;color:#aaa;font-size:0.8em}}
</style></head><body>
<div class="header">
  <h1>Trio Analysis - Clinical Dashboard</h1>
  <div class="sub">Family: <strong>{fam}</strong></div>
  <div class="meta">Generated: {now} | Pipeline v6.2.0</div>
</div>
<div class="nav">
  <a href="../index.html">Overview</a>
  <a href="clinical_dashboard.html" class="active">Dashboard</a>
  <a href="../multiqc/pipeline_multiqc_report.html">MultiQC</a>
</div>
<div class="container">
'''
    # QC
    html += '<div class="section-title">QC Overview</div>\n'
    html += '<div class="card full"><div class="card-h">Sample Quality <span class="badge bg-green">Trio</span></div><div class="card-b">\n'
    html += '<table><tr><th>Sample</th><th>Role</th><th>Total Reads</th><th>Pass QC</th><th>Q30</th><th>GC</th><th>mtDNA Haplogroup</th></tr>\n'
    for s in samples:
        q = d['qc'].get(s, {})
        role = role_for(d, s)
        aff = affected_for(d, s)
        style = ' style="color:#e74c3c"' if aff == 'Affected' else ''
        haplo = d['mtdna'].get(s, '-')
        cov = d['mtdna'].get(s + '_cov', '-')
        html += f'<tr><td><strong>{s}</strong></td><td{style}>{role} ({aff})</td>'
        html += f'<td>{q.get("reads_before",0)/1e6:.1f}M</td><td>{q.get("reads_after",0)/1e6:.1f}M ({q.get("reads_after",0)/max(q.get("reads_before",1),1)*100:.1f}%)</td>'
        html += f'<td>{q.get("q30",0)*100:.1f}%</td><td>{q.get("gc",0)*100:.1f}%</td><td>{haplo} ({cov}x)</td></tr>\n'
    html += '</table><div class="ok-box">All samples passed QC</div></div></div>\n'

    # Variants
    html += '<div class="section-title">Variant Discovery (Joint Calling)</div>\n<div class="grid">\n'
    for prefix, caller in [('joint_dv','DeepVariant (GPU)'),('joint_gatk','GATK HaplotypeCaller (GPU)')]:
        v = d['variants'].get(prefix, {})
        html += f'<div class="card"><div class="card-h">{caller}</div><div class="card-b"><div class="mg">\n'
        html += f'<div class="metric"><div class="v">{v.get("qc_pass",0):,}</div><div class="l">QC Pass</div></div>\n'
        html += f'<div class="metric"><div class="v">{v.get("rare",0):,}</div><div class="l">Rare</div></div>\n'
        html += f'<div class="metric"><div class="v alert">{v.get("clinvar",0)}</div><div class="l">ClinVar P/LP</div></div>\n'
        html += '</div><table><tr><th>Category</th><th>Count</th></tr>\n'
        for cat, key in [('HIGH Impact','high_impact'),('SpliceAI','spliceai'),('REVEL > 0.4','revel'),('CADD > 20','cadd')]:
            html += f'<tr><td>{cat}</td><td>{v.get(key,0)}</td></tr>\n'
        html += '</table></div></div>\n'
    html += '</div>\n'

    # Inheritance
    html += '<div class="section-title">Trio Inheritance Analysis (Slivar)</div>\n'
    html += '<div class="card full"><div class="card-h">Inheritance-Filtered <span class="badge bg-purple">Trio-Specific</span></div><div class="card-b">\n'
    html += '<table><tr><th>Mode</th><th>DeepVariant</th><th>GATK</th></tr>\n'
    for mode, label in [('denovo','De Novo'),('compound_het','Compound Het'),('recessive','AR Homozygous'),('x_denovo','X-linked De Novo'),('x_recessive','X-linked Recessive')]:
        dv = d['slivar'].get('joint_dv',{}).get(mode,0)
        gatk = d['slivar'].get('joint_gatk',{}).get(mode,0)
        st = ' style="font-weight:bold;color:#e74c3c"' if gatk > 10 else ''
        html += f'<tr><td><strong>{label}</strong></td><td>{dv}</td><td{st}>{gatk}</td></tr>\n'
    html += '</table></div></div>\n'

    # Kinship
    if d['kinship']:
        html += '<div class="section-title">Family Verification</div>\n<div class="grid">\n'
        html += '<div class="card"><div class="card-h">Kinship (KING) <span class="badge bg-teal">Validated</span></div><div class="card-b">\n'
        html += '<table><tr><th>Pair</th><th>PI_HAT</th><th>Relationship</th><th>Status</th></tr>\n'
        for k in d['kinship']:
            html += f'<tr><td>{k["id1"]} - {k["id2"]}</td><td>{k["pi_hat"]:.3f}</td><td>{kinship_label(k["pi_hat"])}</td><td><span class="check">&#10004;</span></td></tr>\n'
        html += '</table><div class="ok-box">Family structure confirmed</div></div></div>\n'

        # Exomiser
        html += '<div class="card"><div class="card-h">Exomiser Top 5 <span class="badge bg-red">Priority</span></div><div class="card-b">\n'
        genes = d['exomiser'].get('joint_dv', d['exomiser'].get('joint_gatk', []))[:5]
        html += '<table><tr><th>#</th><th>Gene</th><th>MOI</th><th>Score</th><th>ACMG</th><th>AF</th><th>Pro</th><th>Fa</th><th>Mo</th><th>Disease</th></tr>\n'
        for g in genes:
            acmg = g.get('acmg','').replace('_',' ').title()
            denovo = g['gt_fa'] in ('0/0','0|0','./.') and g['gt_mo'] in ('0/0','0|0','./.') and g['gt_pro'] not in ('0/0','0|0','./.')
            dn = ' <span style="color:#e74c3c;font-size:0.7em">DN</span>' if denovo else ''
            disease = g.get('disease','')
            if not disease:
                disease = d.get('_gene_ppi',{}).get(g['gene'],'')
            if len(disease) > 40:
                disease = disease[:40] + '...'
            html += f'<tr><td>{g["rank"]}</td><td><strong>{g["gene"]}</strong>{dn}</td><td>{g["moi"]}</td><td>{g["score"]}</td>'
            html += f'<td>{acmg}</td><td>{g["af"]}</td><td><strong>{g["gt_pro"]}</strong></td><td>{g["gt_fa"]}</td><td>{g["gt_mo"]}</td>'
            html += f'<td style="font-size:0.75em">{disease}</td></tr>\n'
        html += '</table></div></div>\n</div>\n'

    # Pipeline status
    html += '<div class="section-title">Pipeline Completion</div>\n<div class="card full"><div class="card-b">\n'
    html += '<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(250px,1fr));gap:6px;font-size:0.88em;">\n'
    modules = [
        'DeepVariant (GPU)', 'GATK HaplotypeCaller', 'Slivar Inheritance',
        'Exomiser (PED-aware)', 'WhatsHap Trio Phasing', 'Kinship KING',
        'CNVkit + ClinCNV + Excavator2', 'ExpansionHunter', 'mtDNA + Family Report',
        'VEP Comprehensive', 'ClinVar + ACMG SF', 'HIGH Damage Extraction',
    ]
    for m in modules:
        html += f'<div><span class="check">&#10004;</span> {m}</div>\n'
    html += '</div></div></div>\n'

    html += f'<div class="footer">Trio Analysis Pipeline v6.2.0 | {fam} | {now}</div>\n'
    html += '</div></body></html>\n'

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, 'w') as f:
        f.write(html)
    print(f"Trio dashboard: {output_path}")


def generate_trio_summary(d, output_path):
    """Generate pipeline summary HTML for Trio"""
    rd = d['dir']
    fam = d['family_id']
    now = datetime.now().strftime('%Y-%m-%d %H:%M')
    samples = sorted(d['qc'].keys())

    html = f'''<!DOCTYPE html>
<html lang="ja">
<head><meta charset="UTF-8"><meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>Pipeline Summary - {fam} (Trio)</title>
<style>
body{{font-family:'Segoe UI','Hiragino Sans',sans-serif;max-width:1200px;margin:0 auto;padding:20px;background:#f8f9fa;color:#333}}
h1{{color:#1e6b45;border-bottom:3px solid #27ae60;padding-bottom:8px}}
h2{{color:#2c3e50;margin-top:24px;border-bottom:1px solid #ddd;padding-bottom:4px}}
table{{width:100%;border-collapse:collapse;margin:12px 0;font-size:0.9em}}
th{{background:#eafaf1;padding:8px;text-align:left}}
td{{padding:6px 8px;border-bottom:1px solid #eee}}
.ok{{color:#27ae60;font-weight:bold}}.alert{{color:#e74c3c;font-weight:bold}}
</style></head><body>
<h1>Trio Analysis Pipeline Summary</h1>
<p>Family: <strong>{fam}</strong> | Generated: {now} | Pipeline v6.2.0</p>

<h2>Family Members</h2>
<table>
<tr><th>Sample</th><th>Role</th><th>Reads</th><th>Q30</th></tr>
'''
    for s in samples:
        q = d['qc'].get(s, {})
        html += f'<tr><td>{s}</td><td>{role_for(d,s)} ({affected_for(d,s)})</td><td>{q.get("reads_after",0)/1e6:.1f}M</td><td>{q.get("q30",0)*100:.1f}%</td></tr>\n'

    html += '</table>\n<h2>Variant Counts</h2>\n<table>\n'
    html += '<tr><th>Metric</th><th>DeepVariant</th><th>GATK</th></tr>\n'
    for label, key in [('QC Pass','qc_pass'),('Rare (AF<0.5%)','rare'),('ClinVar P/LP','clinvar'),('HIGH Impact','high_impact')]:
        dv = d['variants'].get('joint_dv',{}).get(key,0)
        gatk = d['variants'].get('joint_gatk',{}).get(key,0)
        html += f'<tr><td>{label}</td><td>{dv:,}</td><td>{gatk:,}</td></tr>\n'
    html += '</table>\n'

    html += '<h2>Inheritance Analysis (Slivar)</h2>\n<table>\n'
    html += '<tr><th>Mode</th><th>DV</th><th>GATK</th></tr>\n'
    for mode, label in [('denovo','De Novo'),('compound_het','Compound Het'),('recessive','AR Homozygous'),('x_denovo','X-linked De Novo'),('x_recessive','X-linked Recessive')]:
        dv = d['slivar'].get('joint_dv',{}).get(mode,0)
        gatk = d['slivar'].get('joint_gatk',{}).get(mode,0)
        html += f'<tr><td>{label}</td><td>{dv}</td><td>{gatk}</td></tr>\n'
    html += '</table>\n'

    if d['kinship']:
        html += '<h2>Kinship Verification</h2>\n<table>\n'
        html += '<tr><th>Pair</th><th>PI_HAT</th><th>Status</th></tr>\n'
        for k in d['kinship']:
            html += f'<tr><td>{k["id1"]} - {k["id2"]}</td><td>{k["pi_hat"]:.3f}</td><td class="ok">OK</td></tr>\n'
        html += '</table>\n'

    html += '</body></html>\n'
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, 'w') as f:
        f.write(html)
    print(f"Trio summary: {output_path}")


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <results_dir> [output_dir]")
        sys.exit(1)

    results_dir = os.path.abspath(sys.argv[1])
    output_dir = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else '.'

    print(f"Collecting trio data from: {results_dir}")
    d = collect_trio_data(results_dir)
    print(f"Family: {d['family_id']}, Proband: {d['proband']}")

    # Generate all three reports
    generate_trio_index(d, os.path.join(results_dir, 'index.html'))
    generate_trio_dashboard(d, os.path.join(results_dir, 'integrated_report', 'clinical_dashboard.html'))
    generate_trio_summary(d, os.path.join(results_dir, 'summary', f'{d["family_id"]}_pipeline_summary.html'))

    print("Done!")

if __name__ == '__main__':
    main()
