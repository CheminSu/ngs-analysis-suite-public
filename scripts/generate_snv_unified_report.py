#!/usr/bin/env python3
"""
SNV Unified Report - DeepVariant / GATK HaplotypeCaller Comparison & Integration
Singleton Pipeline v2.1

Generates:
  - snv_unified_report.xlsx: Multi-sheet comparison (BOTH/DV_ONLY/GATK_ONLY)
  - snv_unified_report.html: Interactive dashboard
"""
import sys, os, glob, gzip, json, re
from collections import defaultdict
from datetime import datetime

# Patient/panel phenotype context for multi-disease genes. Lower-cased keyword
# set from the PHENOTYPE_CONTEXT env var (comma-separated, e.g.
# "developmental,neuro,intellectual,autism"). When a gene maps to several
# diseases, titles matching these keywords are surfaced first. Empty => no
# reordering (all titles still kept).
_PHENO_CTX = {t.strip().lower() for t in os.environ.get('PHENOTYPE_CONTEXT', '').split(',') if t.strip()}


def chrom_sort_key(variant_key):
    """Natural sort key for variant keys like chr1:12345:A:T"""
    chrom = variant_key.split(':')[0]
    pos = int(variant_key.split(':')[1]) if len(variant_key.split(':')) > 1 else 0
    m = re.match(r'chr(\d+|[XYM]+)', chrom)
    if m:
        val = m.group(1)
        if val == 'X':
            order = 23
        elif val == 'Y':
            order = 24
        elif val == 'M':
            order = 25
        else:
            order = int(val)
    else:
        order = 99
    return (order, pos)

try:
    import openpyxl
    from openpyxl.styles import Font, PatternFill, Alignment
    HAS_OPENPYXL = True
except ImportError:
    HAS_OPENPYXL = False


def _clean_score(val):
    """Extract first numeric value from VEP '&'-separated multi-allele scores"""
    if not val or val in ('.', '-', ''):
        return ''
    for part in val.split('&'):
        part = part.strip()
        if part and part != '.':
            try:
                float(part)
                return part
            except ValueError:
                continue
    return ''


def parse_vcf_variants(vcf_path):
    """Parse VCF into dict keyed by chr:pos:ref:alt"""
    variants = {}
    if not vcf_path or not os.path.exists(vcf_path):
        return variants
    opener = gzip.open if vcf_path.endswith('.gz') else open
    try:
        with opener(vcf_path, 'rt') as f:
            csq_fields = []
            for line in f:
                if line.startswith('##INFO=<ID=CSQ'):
                    fmt = line.split('Format: ')[-1].rstrip('">\n')
                    csq_fields = fmt.split('|')
                    continue
                if line.startswith('#'):
                    continue
                cols = line.strip().split('\t')
                if len(cols) < 10:
                    continue
                chrom, pos, vid, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
                key = f'{chrom}:{pos}:{ref}:{alt}'
                # Parse FORMAT
                fmt_keys = cols[8].split(':')
                fmt_vals = cols[9].split(':')
                sd = dict(zip(fmt_keys, fmt_vals))
                dp = sd.get('DP', '-')
                ad = sd.get('AD', '')
                gt = sd.get('GT', '-')
                ab = '-'
                if ad and ',' in ad:
                    try:
                        parts = ad.split(',')
                        ref_c, alt_c = int(parts[0]), int(parts[1])
                        total = ref_c + alt_c
                        ab = f'{alt_c/total:.2f}' if total > 0 else '-'
                    except (ValueError, IndexError):
                        pass
                qual = cols[5]
                filt = cols[6]
                # Parse CSQ
                gene, consequence, hgvsc, hgvsp = '', '', '', ''
                clin_sig, revel, cadd = '', '', ''
                gnomad_af, clinvar_dn, disease = '', '', ''
                info = cols[7]
                spliceai_max, alphamissense, moi = '', '', ''
                hgmd_class, hgmd_phen, gencc_disease = '', '', ''
                if 'CSQ=' in info:
                    csq_str = info.split('CSQ=')[1].split(';')[0]
                    for transcript in csq_str.split(','):
                        fields = transcript.split('|')
                        if csq_fields and len(fields) > 3:
                            fd = dict(zip(csq_fields, fields))
                            if not gene:
                                gene = fd.get('SYMBOL', fd.get('Gene', ''))
                                consequence = fd.get('Consequence', '')
                                hgvsc = fd.get('HGVSc', '').split(':')[-1] if fd.get('HGVSc') else ''
                                hgvsp = fd.get('HGVSp', '').split(':')[-1] if fd.get('HGVSp') else ''
                            if not clin_sig:
                                clin_sig = fd.get('ClinVar_CLNSIG', fd.get('CLIN_SIG', ''))
                            if not revel:
                                revel = _clean_score(fd.get('REVEL_score', ''))
                            if not cadd:
                                cadd = _clean_score(fd.get('CADD_phred', ''))
                            if not gnomad_af:
                                gnomad_af = _clean_score(fd.get('gnomADg_AF', '')) or _clean_score(fd.get('gnomADe_AF', ''))
                            if not clinvar_dn:
                                clinvar_dn = fd.get('ClinVar_CLNDN', fd.get('clinvar_trait', ''))
                            if not disease:
                                disease = fd.get('Disease_description', fd.get('MIM_disease', ''))
                            if not gencc_disease:
                                gencc_disease = fd.get('GenCC_disease_title', '')
                            if not hgmd_class:
                                hgmd_class = fd.get('HGMD_CLASS', '')
                                hgmd_phen = fd.get('HGMD_PHEN', '')
                            # SpliceAI max delta score
                            if not spliceai_max:
                                ds_vals = []
                                for ds_key in ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']:
                                    cleaned = _clean_score(fd.get(ds_key, ''))
                                    if cleaned:
                                        try:
                                            ds_vals.append(float(cleaned))
                                        except (ValueError, TypeError):
                                            pass
                                if ds_vals:
                                    spliceai_max = f'{max(ds_vals):.2f}'
                            # AlphaMissense
                            if not alphamissense:
                                am_score = _clean_score(fd.get('AlphaMissense_score', ''))
                                am_pred = fd.get('AlphaMissense_pred', '')
                                if am_score:
                                    alphamissense = am_score
                                elif am_pred and am_pred not in ('.', ''):
                                    # Clean pred too (e.g. ".&.&benign")
                                    for p in am_pred.split('&'):
                                        if p.strip() and p.strip() != '.':
                                            alphamissense = p.strip(); break
                            # MOI (Mode of Inheritance)
                            if not moi:
                                gencc_moi = fd.get('GenCC_model_of_inheritance', '')
                                if gencc_moi and gencc_moi not in ('.', '', 'Unknown'):
                                    raw = gencc_moi.replace('Autosomal_dominant', 'AD').replace('Autosomal_recessive', 'AR').replace('X-linked_recessive', 'XLR').replace('X-linked_dominant', 'XLD').replace('X-linked', 'XL').replace('Mitochondrial', 'MT').replace('Semidominant', 'SD')
                                    # Deduplicate: "AD/AD/AR/AD" -> "AD/AR"
                                    parts = raw.replace('&', '/').split('/')
                                    seen = []
                                    for p in parts:
                                        p = p.strip()
                                        if p and p != 'Unknown' and p not in seen:
                                            seen.append(p)
                                    moi = '/'.join(seen) if seen else ''
                            break

                # Disease: prefer ClinVar CLNDN > GenCC > HGMD > OMIM
                # Source tag: [C]=ClinVar, [G]=GenCC, [H]=HGMD, [O]=OMIM
                import re as _re
                disease_name = ''
                disease_src = ''
                _generic_diseases = {'not_provided', 'not_specified', 'not provided', 'not specified',
                    'Inborn_genetic_diseases', 'Inborn genetic diseases',
                    'Rare genetic disease', 'Hereditary disease', 'See cases'}
                def _pick_disease(raw, src_tag):
                    """Collect ALL non-generic disease names, joined with '; '.

                    Splits on ';', '&' and '|'. Genes map to several diseases and
                    dbNSFP packs multiple GenCC titles into one ';'-separated field
                    (e.g. TAOK2 = "immunodeficiency disease;autism spectrum
                    disorder"); keeping only the first entry would silently drop the
                    clinically relevant one. With a phenotype context set, matching
                    titles lead."""
                    if not raw or raw in ('.', '-', ''):
                        return None, None
                    names = []
                    for entry in raw.replace('_', ' ').replace('|', '&').replace(';', '&').replace('%2C', ',').split('&'):
                        entry = entry.strip().strip('"')
                        if not entry or entry.lower() in ('not provided', 'not specified') or entry in _generic_diseases:
                            continue
                        if entry not in names:
                            names.append(entry)
                    if not names:
                        return None, None
                    if _PHENO_CTX:
                        _match = [n for n in names if any(t in n.lower() for t in _PHENO_CTX)]
                        _rest = [n for n in names if n not in _match]
                        names = _match + _rest
                    return '; '.join(names), src_tag
                # Try sources in priority order
                for raw_val, tag in [
                    (clinvar_dn, '[C]'),
                    (gencc_disease, '[G]'),
                    (hgmd_phen, '[H]'),
                ]:
                    dn, dt = _pick_disease(raw_val, tag)
                    if dn:
                        disease_name, disease_src = dn, dt
                        break
                if not disease_name and disease:
                    m = _re.search(r'DISEASE:\s*([^(\[{]+)', disease.replace('_', ' '))
                    if m:
                        _om = m.group(1).strip().rstrip('. ')
                        if _om and _om.lower() not in ('not provided', 'not specified') and _om not in _generic_diseases:
                            disease_name, disease_src = _om, '[O]'
                if disease_name and disease_src:
                    disease_name = f'{disease_name} {disease_src}'

                # HGMD classification
                hgmd_display = ''
                if hgmd_class and hgmd_class not in ('.', '-', ''):
                    hgmd_display = hgmd_class

                variants[key] = {
                    'chrom': chrom, 'pos': pos, 'ref': ref, 'alt': alt,
                    'gene': gene, 'consequence': consequence,
                    'hgvsc': hgvsc, 'hgvsp': hgvsp,
                    'gt': gt, 'dp': dp, 'ab': ab, 'qual': qual, 'filter': filt,
                    'clin_sig': clin_sig, 'revel': revel, 'cadd': cadd,
                    'gnomad_af': gnomad_af, 'disease': disease_name,
                    'spliceai': spliceai_max, 'alphamissense': alphamissense,
                    'moi': moi, 'hgmd': hgmd_display,
                }
    except Exception as e:
        print(f"Warning: {e} (parsed {len(variants)} variants so far)", file=sys.stderr)
    return variants


_TOMMO61K_DIR = '/data/extradrive21/NGS/reference/JMORP'
_TOMMO61K_PATTERN = 'tommo-61kjpn-20250616-GRCh38-snvindel-af-autosome-{chrom}.vcf.gz'

def load_tommo_af(tommo_vcf, target_variants):
    """Load ToMMo 61K AF for target variant positions via bcftools (fast, per-chrom)."""
    tommo_af = {}
    # Group by chromosome
    by_chrom = {}
    for key in target_variants:
        parts = key.split(':')
        chrom = parts[0]
        by_chrom.setdefault(chrom, set()).add(f'{chrom}:{parts[1]}')
    for chrom, region_set in by_chrom.items():
        vcf_path = os.path.join(_TOMMO61K_DIR, _TOMMO61K_PATTERN.format(chrom=chrom))
        if not os.path.exists(vcf_path):
            continue
        regions = list(region_set)
        for i in range(0, len(regions), 1000):
            batch = regions[i:i + 1000]
            try:
                result = subprocess.run(
                    ['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\t%AF\n',
                     '-r', ','.join(batch), vcf_path],
                    capture_output=True, text=True, timeout=60)
                for line in result.stdout.strip().split('\n'):
                    if not line:
                        continue
                    p = line.split('\t')
                    if len(p) >= 5:
                        alts = p[3].split(',')
                        afs = p[4].split(',')
                        for j, alt in enumerate(alts):
                            af = afs[j] if j < len(afs) else afs[0]
                            tommo_af[f'{p[0]}:{p[1]}:{p[2]}:{alt}'] = af
            except Exception:
                pass
    return tommo_af


def classify_variants(dv_vars, gatk_vars):
    """Classify variants into BOTH, DV_ONLY, GATK_ONLY"""
    all_keys = set(dv_vars.keys()) | set(gatk_vars.keys())
    both, dv_only, gatk_only = [], [], []
    for key in sorted(all_keys, key=chrom_sort_key):
        in_dv = key in dv_vars
        in_gatk = key in gatk_vars
        if in_dv and in_gatk:
            v = gatk_vars[key].copy()
            v['dv_dp'] = dv_vars[key]['dp']
            v['dv_ab'] = dv_vars[key]['ab']
            v['dv_qual'] = dv_vars[key]['qual']
            v['gatk_dp'] = gatk_vars[key]['dp']
            v['gatk_ab'] = gatk_vars[key]['ab']
            v['gatk_qual'] = gatk_vars[key]['qual']
            v['category'] = 'BOTH'
            both.append(v)
        elif in_dv:
            v = dv_vars[key].copy()
            v['dv_dp'] = v['dp']
            v['dv_ab'] = v['ab']
            v['dv_qual'] = v['qual']
            v['gatk_dp'] = '-'
            v['gatk_ab'] = '-'
            v['gatk_qual'] = '-'
            v['category'] = 'DV_ONLY'
            dv_only.append(v)
        else:
            v = gatk_vars[key].copy()
            v['dv_dp'] = '-'
            v['dv_ab'] = '-'
            v['dv_qual'] = '-'
            v['gatk_dp'] = v['dp']
            v['gatk_ab'] = v['ab']
            v['gatk_qual'] = v['qual']
            v['category'] = 'GATK_ONLY'
            gatk_only.append(v)
    return both, dv_only, gatk_only


def generate_html(both, dv_only, gatk_only, dv_total, gatk_total, output_path, sample):
    now = datetime.now().strftime('%Y-%m-%d %H:%M')
    n_both = len(both)
    n_dv = len(dv_only)
    n_gatk = len(gatk_only)
    concordance = n_both / max(1, n_both + n_dv + n_gatk) * 100

    # Filter conditions from params (or defaults)
    filter_info = {
        'min_dp': '10-15', 'gq_strict': '30', 'ab_range': '0.3-0.7',
        'af_gnomad_max': '0.005 (0.5%)',
    }

    html = f"""<!DOCTYPE html>
<html lang="ja"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1.0">
<title>SNV Unified Report - {sample}</title>
<style>
*{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:'Segoe UI','Hiragino Sans',sans-serif;background:#f0f2f5;color:#333;line-height:1.6}}
.header{{background:linear-gradient(135deg,#1a252f,#922b21);color:white;padding:28px 40px}}
.header h1{{font-size:1.6em;margin-bottom:4px}}
.header .sub{{opacity:0.9;font-size:0.95em}}
.container{{max-width:1500px;margin:0 auto;padding:20px 40px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:14px;margin-bottom:20px}}
.metric{{text-align:center;padding:16px;background:white;border-radius:10px;box-shadow:0 2px 6px rgba(0,0,0,0.07)}}
.metric .v{{font-size:1.8em;font-weight:bold;color:#2980b9}}
.metric .v.red{{color:#e74c3c}} .metric .v.green{{color:#27ae60}} .metric .v.orange{{color:#e67e22}}
.metric .l{{font-size:0.8em;color:#666;margin-top:2px}}
.card{{background:white;border-radius:10px;box-shadow:0 2px 6px rgba(0,0,0,0.07);margin-bottom:18px;overflow:hidden}}
.card-h{{padding:14px 20px;font-weight:bold;border-bottom:1px solid #eee;display:flex;align-items:center;gap:8px}}
.card-b{{padding:16px 20px;overflow-x:auto}}
.badge{{display:inline-block;padding:2px 10px;border-radius:12px;font-size:0.75em;color:white}}
.bg-green{{background:#27ae60}} .bg-blue{{background:#3498db}} .bg-orange{{background:#e67e22}} .bg-red{{background:#e74c3c}}
table{{width:100%;border-collapse:collapse;font-size:0.82em;min-width:1000px}}
th{{background:#f0f4f8;padding:8px;text-align:left;font-weight:600;position:sticky;top:0}}
td{{padding:6px 8px;border-bottom:1px solid #eee}}
tr:hover{{background:#fafafa}}
.cat-both{{background:#eafaf1;color:#1e8449;padding:2px 8px;border-radius:4px;font-weight:bold;font-size:0.85em}}
.cat-dv{{background:#eaf2f8;color:#2471a3;padding:2px 8px;border-radius:4px;font-weight:bold;font-size:0.85em}}
.cat-gatk{{background:#fef9e7;color:#7d6608;padding:2px 8px;border-radius:4px;font-weight:bold;font-size:0.85em}}
.footer{{text-align:center;padding:20px;color:#aaa;font-size:0.8em}}
.tab-nav{{display:flex;gap:0;margin-bottom:0}}
.tab-btn{{padding:10px 20px;cursor:pointer;background:#ecf0f1;border:none;font-size:0.9em;border-bottom:3px solid transparent}}
.tab-btn.active{{background:white;border-bottom-color:#e74c3c;font-weight:bold}}
.tab-content{{display:none}} .tab-content.active{{display:block}}
</style>
<script>
function showTab(id){{
  document.querySelectorAll('.tab-content').forEach(e=>e.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(e=>e.classList.remove('active'));
  document.getElementById(id).classList.add('active');
  event.target.classList.add('active');
}}
function sortTable(tableId, col){{
  var table=document.getElementById(tableId);
  if(!table)return;
  var rows=Array.from(table.querySelectorAll('tbody tr'));
  var asc=table.dataset.sortCol==col?!(table.dataset.sortAsc=='true'):true;
  table.dataset.sortCol=col;table.dataset.sortAsc=asc;
  rows.sort(function(a,b){{
    var av=a.cells[col].textContent.trim();
    var bv=b.cells[col].textContent.trim();
    var an=parseFloat(av.replace(/,/g,''));
    var bn=parseFloat(bv.replace(/,/g,''));
    if(!isNaN(an)&&!isNaN(bn))return asc?an-bn:bn-an;
    return asc?av.localeCompare(bv):bv.localeCompare(av);
  }});
  var tbody=table.querySelector('tbody');
  rows.forEach(function(r){{tbody.appendChild(r)}});
  // Update header indicators
  table.querySelectorAll('th').forEach(function(th,i){{
    th.style.cursor='pointer';
    var base=th.textContent.replace(/ [▲▼]/g,'');
    th.textContent=i==col?base+(asc?' ▲':' ▼'):base;
  }});
}}
</script>
</head><body>
<div class="header">
  <h1>SNV Unified Report</h1>
  <div class="sub">DeepVariant + GATK HaplotypeCaller Concordance | Sample: <strong>{sample}</strong></div>
</div>
<div class="container">
<div class="grid">
  <div class="metric"><div class="v">{dv_total:,}</div><div class="l">DeepVariant (AF filtered)</div></div>
  <div class="metric"><div class="v">{gatk_total:,}</div><div class="l">GATK HC (AF filtered)</div></div>
  <div class="metric"><div class="v green">{n_both:,}</div><div class="l">BOTH (concordant)</div></div>
  <div class="metric"><div class="v blue">{n_dv:,}</div><div class="l">DV Only</div></div>
  <div class="metric"><div class="v orange">{n_gatk:,}</div><div class="l">GATK Only</div></div>
  <div class="metric"><div class="v {'green' if concordance > 80 else 'orange'}">{concordance:.1f}%</div><div class="l">Concordance</div></div>
</div>

<div class="card"><div class="card-h">Filtering Conditions <span class="badge bg-blue">Pipeline v2.1</span></div><div class="card-b">
<div style="font-size:0.88em">
  <div style="margin-bottom:12px">
    <strong>1. Variant Calling (Dual Caller)</strong>
    <table style="margin-top:4px;font-size:0.95em;min-width:auto">
      <tr><td style="width:120px">DeepVariant</td><td>Parabricks GPU (gVCF mode) &rarr; GLnexus joint genotyping</td></tr>
      <tr><td>GATK HC</td><td>Parabricks GPU (gVCF mode) &rarr; CombineGVCFs + GenotypeGVCFs</td></tr>
    </table>
  </div>
  <div style="margin-bottom:12px">
    <strong>2. GATK Hard Filter (GATK Best Practices)</strong>
    <table style="margin-top:4px;font-size:0.95em;min-width:auto">
      <tr><th style="background:#e8f8f5">SNP Filters</th><th style="background:#e8f8f5">Threshold</th><th style="background:#fef9e7">INDEL Filters</th><th style="background:#fef9e7">Threshold</th></tr>
      <tr><td>QualByDepth (QD)</td><td>&ge; 2.0</td><td>QualByDepth (QD)</td><td>&ge; 2.0</td></tr>
      <tr><td>FisherStrand (FS)</td><td>&le; 60.0</td><td>FisherStrand (FS)</td><td>&le; 200.0</td></tr>
      <tr><td>StrandOddsRatio (SOR)</td><td>&le; 3.0</td><td>StrandOddsRatio (SOR)</td><td>&le; 10.0</td></tr>
      <tr><td>RMSMappingQuality (MQ)</td><td>&ge; 40.0</td><td>ReadPosRankSum</td><td>&ge; -20.0</td></tr>
      <tr><td>MappingQualRankSum</td><td>&ge; -12.5</td><td></td><td></td></tr>
      <tr><td>ReadPosRankSum</td><td>&ge; -8.0</td><td></td><td></td></tr>
    </table>
  </div>
  <div style="margin-bottom:12px">
    <strong>3. Quality Filter (bcftools)</strong>
    <table style="margin-top:4px;font-size:0.95em;min-width:auto">
      <tr><td style="width:180px">Depth (DP)</td><td>&ge; {filter_info['min_dp']}</td></tr>
      <tr><td>Genotype Quality (GQ)</td><td>&ge; {filter_info['gq_strict']}</td></tr>
      <tr><td>Allele Balance (AB)</td><td>{filter_info['ab_range']} (het calls)</td></tr>
    </table>
  </div>
  <div style="margin-bottom:12px">
    <strong>4. Population AF Filter</strong>
    <table style="margin-top:4px;font-size:0.95em;min-width:auto">
      <tr><td style="width:180px">gnomAD AF</td><td>&lt; {filter_info['af_gnomad_max']}</td></tr>
      <tr><td>ToMMo 60KJPN</td><td>Annotation only (not filtered)</td></tr>
    </table>
  </div>
  <div style="margin-bottom:12px">
    <strong>5. Annotation</strong><br>
    VEP 115 + dbNSFP 5.3.1a + SpliceAI + ClinVar + HGMD Pro 2024.3 + CADD + AlphaMissense + G2P
  </div>
  <div>
    <strong>6. Pathogenicity Score Interpretation</strong>
    <table style="margin-top:4px;font-size:0.95em;min-width:auto">
      <tr style="background:#2c3e50;color:white"><th>Score</th><th>Likely Pathogenic</th><th>Possibly Damaging</th><th>Likely Benign</th></tr>
      <tr><td style="font-weight:bold">REVEL</td><td style="color:#c0392b;font-weight:bold">&ge; 0.75</td><td style="color:#e67e22">0.5 - 0.75</td><td style="color:#27ae60">&lt; 0.5</td></tr>
      <tr><td style="font-weight:bold">CADD (Phred)</td><td style="color:#c0392b;font-weight:bold">&ge; 30 (top 0.1%)</td><td style="color:#e67e22">20 - 30 (top 1%)</td><td style="color:#27ae60">&lt; 20</td></tr>
      <tr><td style="font-weight:bold">SpliceAI (DS max)</td><td style="color:#c0392b;font-weight:bold">&ge; 0.8</td><td style="color:#e67e22">0.5 - 0.8</td><td style="color:#27ae60">&lt; 0.2</td></tr>
      <tr><td style="font-weight:bold">AlphaMissense</td><td style="color:#c0392b;font-weight:bold">&ge; 0.564</td><td style="color:#e67e22">0.34 - 0.564</td><td style="color:#27ae60">&lt; 0.34</td></tr>
    </table>
  </div>
</div>
</div></div>
"""

    # Tabs
    html += '<div class="card"><div class="tab-nav">\n'
    html += f'<button class="tab-btn active" onclick="showTab(\'tab-both\')">BOTH ({n_both:,})</button>\n'
    html += f'<button class="tab-btn" onclick="showTab(\'tab-dv\')">DV Only ({n_dv:,})</button>\n'
    html += f'<button class="tab-btn" onclick="showTab(\'tab-gatk\')">GATK Only ({n_gatk:,})</button>\n'
    html += '</div>\n'

    def variant_table(variants, tab_id, active=False):
        cls = 'active' if active else ''
        tid = f'tbl_{tab_id}'
        h = f'<div id="{tab_id}" class="tab-content {cls}"><div class="card-b">\n'
        cols = ['Chr','Pos','Ref','Alt','Gene','Consequence','HGVSp',
                'Disease','MOI','HGMD','ClinVar','gnomAD AF','ToMMo 60K',
                'SpliceAI','REVEL','CADD','AM',
                'DV DP','DV AB','GATK DP','GATK AB']
        h += f'<table id="{tid}"><thead><tr>'
        for ci, col_name in enumerate(cols):
            h += f'<th onclick="sortTable(\'{tid}\',{ci})" style="cursor:pointer">{col_name}</th>'
        h += '</tr></thead><tbody>\n'
        for v in variants[:500]:
            clin = v.get('clin_sig', '')
            clin_short = clin.replace('_', ' ') if clin else '-'
            clin_style = 'color:#c0392b;font-weight:bold' if 'athogenic' in clin else ''
            revel = v.get('revel', '-')
            cadd = v.get('cadd', '-')
            gnomad = v.get('gnomad_af', '')
            try:
                gnomad_str = f'{float(gnomad):.4f}' if gnomad and gnomad not in ('.', '-', '') else '-'
            except ValueError:
                gnomad_str = '-'
            disease = v.get('disease', '')
            disease_display = disease if disease and disease != '-' else '-'
            h += f'<tr><td>{v["chrom"]}</td><td>{v["pos"]}</td>'
            h += f'<td style="font-family:monospace;font-size:0.85em">{v["ref"]}</td>'
            h += f'<td style="font-family:monospace;font-size:0.85em;color:#c0392b">{v["alt"]}</td>'
            h += f'<td style="font-weight:bold">{v["gene"]}</td>'
            h += f'<td style="font-size:0.82em">{v["consequence"].split("&")[0] if v["consequence"] else "-"}</td>'
            h += f'<td style="font-size:0.82em;font-family:monospace">{v["hgvsp"] or "-"}</td>'
            h += f'<td style="font-size:0.82em;max-width:250px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap" title="{disease_display}">{disease_display}</td>'
            moi_val = v.get('moi', '')
            moi_display = moi_val if moi_val else '-'
            moi_color = '#c0392b' if 'AD' in moi_display and moi_display != '-' else ('#2471a3' if 'AR' in moi_display else '#666')
            h += f'<td style="font-size:0.82em;font-weight:bold;color:{moi_color};text-align:center">{moi_display}</td>'
            hgmd_val = v.get('hgmd', '')
            hgmd_display = hgmd_val if hgmd_val else '-'
            hgmd_style = 'color:#c0392b;font-weight:bold' if hgmd_val == 'DM' else ('color:#e67e22;font-weight:bold' if hgmd_val == 'DM?' else 'color:#888')
            h += f'<td style="font-size:0.82em;{hgmd_style};text-align:center">{hgmd_display}</td>'
            h += f'<td style="{clin_style};font-size:0.82em">{clin_short}</td>'
            tommo = v.get('tommo_af', '')
            try:
                tommo_str = f'{float(tommo):.4f}' if tommo and tommo not in ('.', '-', '') else '-'
            except ValueError:
                tommo_str = '-'
            spliceai = v.get('spliceai', '')
            am = v.get('alphamissense', '')
            # Color coding for pathogenicity scores
            def score_cell(val, thresholds):
                if not val or val in ('.', '-', ''):
                    return '-'
                try:
                    fv = float(val)
                    color = '#c0392b' if fv >= thresholds[0] else ('#e67e22' if fv >= thresholds[1] else '#888')
                    return f'<span style="color:{color};font-weight:{"bold" if fv >= thresholds[1] else "normal"}">{fv:.2f}</span>'
                except (ValueError, TypeError):
                    return val[:6] if val else '-'
            h += f'<td style="font-size:0.82em">{gnomad_str}</td>'
            h += f'<td style="font-size:0.82em;color:#e67e22">{tommo_str}</td>'
            h += f'<td style="font-size:0.82em">{score_cell(spliceai, (0.8, 0.5))}</td>'
            h += f'<td style="font-size:0.82em">{score_cell(revel, (0.75, 0.5))}</td>'
            h += f'<td style="font-size:0.82em">{score_cell(cadd, (30, 20))}</td>'
            h += f'<td style="font-size:0.82em">{score_cell(am, (0.564, 0.34))}</td>'
            h += f'<td>{v["dv_dp"]}</td><td>{v["dv_ab"]}</td>'
            h += f'<td>{v["gatk_dp"]}</td><td>{v["gatk_ab"]}</td></tr>\n'
        h += '</tbody>'
        if len(variants) > 500:
            h += f'<tfoot><tr><td colspan="21" style="text-align:center;color:#888">...and {len(variants)-500} more (see Excel for full list)</td></tr></tfoot>\n'
        h += '</table></div></div>\n'
        return h

    html += variant_table(both, 'tab-both', active=True)
    html += variant_table(dv_only, 'tab-dv')
    html += variant_table(gatk_only, 'tab-gatk')
    html += '</div>\n'  # card

    html += f'<div class="footer">Singleton Pipeline v2.1 SNV Unified Report | {now}</div>\n'
    html += '</div></body></html>'

    with open(output_path, 'w') as f:
        f.write(html)
    print(f"HTML: {output_path}")


def generate_excel(both, dv_only, gatk_only, dv_total, gatk_total, output_path, sample):
    if not HAS_OPENPYXL:
        print("WARNING: openpyxl not installed")
        return

    wb = openpyxl.Workbook()
    hfont = Font(name='Arial', size=10, bold=True, color='FFFFFF')
    hfill_both = PatternFill(start_color='27AE60', end_color='27AE60', fill_type='solid')
    hfill_dv = PatternFill(start_color='2980B9', end_color='2980B9', fill_type='solid')
    hfill_gatk = PatternFill(start_color='E67E22', end_color='E67E22', fill_type='solid')
    hfill_sum = PatternFill(start_color='2C3E50', end_color='2C3E50', fill_type='solid')

    headers = ['Chr', 'Pos', 'Ref', 'Alt', 'Gene', 'Consequence', 'HGVSc', 'HGVSp',
               'Disease', 'MOI', 'HGMD', 'ClinVar', 'gnomAD_AF', 'ToMMo_60K_AF',
               'SpliceAI', 'REVEL', 'CADD', 'AlphaMissense',
               'DV_DP', 'DV_AB', 'DV_QUAL', 'GATK_DP', 'GATK_AB', 'GATK_QUAL', 'Category']

    # Summary sheet
    ws = wb.active
    ws.title = 'Summary'
    summary = [
        ('SNV Unified Report', ''),
        ('Sample', sample),
        ('Generated', datetime.now().strftime('%Y-%m-%d %H:%M')),
        ('', ''),
        ('DeepVariant AF-filtered', dv_total),
        ('GATK HC AF-filtered', gatk_total),
        ('', ''),
        ('BOTH (concordant)', len(both)),
        ('DV Only', len(dv_only)),
        ('GATK Only', len(gatk_only)),
        ('Concordance', f'{len(both)/max(1,len(both)+len(dv_only)+len(gatk_only))*100:.1f}%'),
    ]
    for i, (k, v) in enumerate(summary, 1):
        c1 = ws.cell(row=i, column=1, value=k)
        ws.cell(row=i, column=2, value=v)
        if k and not k.startswith(' '):
            c1.font = Font(bold=True)
    ws.column_dimensions['A'].width = 25
    ws.column_dimensions['B'].width = 15

    def write_sheet(ws, variants, hfill):
        for j, h in enumerate(headers, 1):
            c = ws.cell(row=1, column=j, value=h)
            c.font = hfont
            c.fill = hfill
        for i, v in enumerate(variants, 2):
            ws.cell(row=i, column=1, value=v['chrom'])
            ws.cell(row=i, column=2, value=int(v['pos']))
            ws.cell(row=i, column=3, value=v['ref'])
            ws.cell(row=i, column=4, value=v['alt'])
            ws.cell(row=i, column=5, value=v['gene'])
            ws.cell(row=i, column=6, value=v['consequence'])
            ws.cell(row=i, column=7, value=v['hgvsc'])
            ws.cell(row=i, column=8, value=v['hgvsp'])
            ws.cell(row=i, column=9, value=v.get('disease', ''))
            ws.cell(row=i, column=10, value=v.get('moi', ''))
            ws.cell(row=i, column=11, value=v.get('hgmd', ''))
            ws.cell(row=i, column=12, value=v.get('clin_sig', ''))
            ws.cell(row=i, column=13, value=v.get('gnomad_af', ''))
            ws.cell(row=i, column=14, value=v.get('tommo_af', ''))
            ws.cell(row=i, column=15, value=v.get('spliceai', ''))
            ws.cell(row=i, column=16, value=v.get('revel', ''))
            ws.cell(row=i, column=17, value=v.get('cadd', ''))
            ws.cell(row=i, column=18, value=v.get('alphamissense', ''))
            ws.cell(row=i, column=19, value=v.get('dv_dp', '-'))
            ws.cell(row=i, column=20, value=v.get('dv_ab', '-'))
            ws.cell(row=i, column=21, value=v.get('dv_qual', '-'))
            ws.cell(row=i, column=22, value=v.get('gatk_dp', '-'))
            ws.cell(row=i, column=23, value=v.get('gatk_ab', '-'))
            ws.cell(row=i, column=24, value=v.get('gatk_qual', '-'))
            ws.cell(row=i, column=25, value=v.get('category', ''))

    ws_both = wb.create_sheet(f'BOTH ({len(both)})')
    write_sheet(ws_both, both, hfill_both)

    ws_dv = wb.create_sheet(f'DV_ONLY ({len(dv_only)})')
    write_sheet(ws_dv, dv_only, hfill_dv)

    ws_gatk = wb.create_sheet(f'GATK_ONLY ({len(gatk_only)})')
    write_sheet(ws_gatk, gatk_only, hfill_gatk)

    wb.save(output_path)
    print(f"Excel: {output_path}")


def main():
    if len(sys.argv) < 2:
        print(f"Usage: {sys.argv[0]} <results_dir>")
        sys.exit(1)

    results_dir = os.path.abspath(sys.argv[1])

    # Find DV and GATK AF-filtered VCFs
    dv_vcf = glob.glob(os.path.join(results_dir, 'filtering/af/*dv*af_filtered.vcf.gz'))
    gatk_vcf = glob.glob(os.path.join(results_dir, 'filtering/af/*gatk*af_filtered.vcf.gz'))

    if not dv_vcf and not gatk_vcf:
        # Try any af_filtered
        all_af = glob.glob(os.path.join(results_dir, 'filtering/af/*af_filtered.vcf.gz'))
        if len(all_af) == 1:
            print("Only one caller found, cannot create unified report")
            sys.exit(0)

    dv_path = dv_vcf[0] if dv_vcf else ''
    gatk_path = gatk_vcf[0] if gatk_vcf else ''

    # Detect sample ID
    gcnv_qc = glob.glob(os.path.join(results_dir, 'cnv/gatk_gcnv/*_gcnv_qc.tsv'))
    sample = os.path.basename(gcnv_qc[0]).replace('_gcnv_qc.tsv', '') if gcnv_qc else 'Unknown'

    print(f"Sample: {sample}")
    print(f"DV VCF: {os.path.basename(dv_path) if dv_path else 'NOT FOUND'}")
    print(f"GATK VCF: {os.path.basename(gatk_path) if gatk_path else 'NOT FOUND'}")

    print("Parsing DV variants...")
    dv_vars = parse_vcf_variants(dv_path)
    print(f"  DV: {len(dv_vars)} variants")

    print("Parsing GATK variants...")
    gatk_vars = parse_vcf_variants(gatk_path)
    print(f"  GATK: {len(gatk_vars)} variants")

    print("Classifying...")
    both, dv_only, gatk_only = classify_variants(dv_vars, gatk_vars)
    print(f"  BOTH: {len(both)}, DV_ONLY: {len(dv_only)}, GATK_ONLY: {len(gatk_only)}")

    # Load ToMMo 61KJPN AF (per-chrom bcftools lookup)
    all_keys = set()
    for v in both + dv_only + gatk_only:
        all_keys.add(f'{v["chrom"]}:{v["pos"]}:{v["ref"]}:{v["alt"]}')
    print(f"Loading ToMMo 61KJPN AF for {len(all_keys)} variants...")
    tommo_af = load_tommo_af(None, all_keys)
    print(f"  ToMMo matched: {len(tommo_af)} variants")

    # Add ToMMo AF to all variants
    for vlist in [both, dv_only, gatk_only]:
        for v in vlist:
            vkey = f'{v["chrom"]}:{v["pos"]}:{v["ref"]}:{v["alt"]}'
            v['tommo_af'] = tommo_af.get(vkey, '')

    out_dir = os.path.join(results_dir, 'snv_unified')
    os.makedirs(out_dir, exist_ok=True)

    generate_html(both, dv_only, gatk_only,
                  len(dv_vars), len(gatk_vars),
                  os.path.join(out_dir, 'snv_unified_report.html'), sample)

    generate_excel(both, dv_only, gatk_only,
                   len(dv_vars), len(gatk_vars),
                   os.path.join(out_dir, 'snv_unified_report.xlsx'), sample)

    print("Done!")


if __name__ == '__main__':
    main()
