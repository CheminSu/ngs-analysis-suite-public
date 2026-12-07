#!/usr/bin/env python3
"""
clinical_sheet.py — Singleton Pipeline v2 Clinical_sheet generator (v2)
======================================================================

VEP でアノテーションした VCF から、臨床判断に必要な最小限の情報だけを
1 枚の Excel シート (Clinical_sheet) にまとめて出力する。

v2 の新機能:
    - 複数コーラー統合: DeepVariant と GATK の VEP-VCF を統合し、Caller 列
      (DV / GATK / BOTH) で由来を表示（--vcf を複数指定）。
    - ToMMo AF 補完: VEP に ToMMo が付いていない VCF でも、ToMMo 61KJPN VCF を
      tabix 参照して日本人アレル頻度 (ToMMo_AF) を埋める（--tommo-vcf）。

対象バリアント:
    エクソン内、およびエクソン ±10 bp（近傍スプライス領域）のバリアントのみ。
    - EXON フィールドが非空 → エクソン内（保持）
    - イントロンでも HGVSc の +N/-N オフセットが |N| <= pad → 保持
    - splice_donor / splice_acceptor / splice_region → 保持

Usage:
    # 単一 VCF（後方互換）
    python3 clinical_sheet.py in_vep.vcf.gz out.xlsx [--pad 10] [--tommo-vcf T.vcf.gz]

    # DV + GATK 統合
    python3 clinical_sheet.py --out out.xlsx \\
        --vcf DV=dv_vep.vcf.gz --vcf GATK=gatk_vep.vcf.gz \\
        --tommo-vcf tommo-61kjpn.vcf.gz --pad 10

CSQ 解析ロジックは実績のある vcf_to_excel_pysam.py を再利用する。
"""

import sys
import os
import re
import gzip
import argparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vcf_to_excel_pysam import (  # noqa: E402
    parse_vcf_pysam,
    get_spliceai_max,
    get_alphamissense,
)

try:
    import pysam
except ImportError:
    pysam = None


# ── イントロンオフセット解析 (HGVSc の "c.1234+5" / "c.1234-8" 部分) ───────────
_INTRON_OFFSET_RE = re.compile(r'\d+([+-]\d+)')
_SPLICE_TERMS = ('splice_donor', 'splice_acceptor', 'splice_region',
                 'splice_polypyrimidine', 'splice_donor_5th', 'splice_donor_region')


def intron_offset_min(hgvsc):
    """HGVSc からエクソン境界までの最小イントロン距離 (bp)。エクソン内/不能なら None。"""
    if not hgvsc or 'c.' not in hgvsc:
        return None
    cpart = hgvsc.split('c.', 1)[1]
    offs = _INTRON_OFFSET_RE.findall(cpart)
    if not offs:
        return None
    return min(abs(int(o)) for o in offs)


def is_exon_pm10(record, pad=10):
    """エクソン内、またはエクソン ±pad bp のバリアントか判定。"""
    exon = str(record.get('EXON', '') or '').strip()
    if exon and exon != '.':
        return True
    dist = intron_offset_min(str(record.get('HGVSc', '') or ''))
    if dist is not None and dist <= pad:
        return True
    cons = str(record.get('Consequence', '') or '').lower()
    if any(term in cons for term in _SPLICE_TERMS):
        return True
    return False


# ── ToMMo 61KJPN tabix ルックアップ ───────────────────────────────────────────
class ToMMoLookup:
    """ToMMo 61KJPN VCF を tabix 参照して (chrom,pos,ref,alt) の AF を返す。"""

    def __init__(self, vcf_path):
        self.vf = None
        self.has_chr = True
        if not vcf_path:
            return
        if pysam is None:
            print('[clinical_sheet] WARN: pysam unavailable; ToMMo lookup disabled',
                  file=sys.stderr)
            return
        if not os.path.exists(vcf_path):
            print(f'[clinical_sheet] WARN: ToMMo VCF not found: {vcf_path}', file=sys.stderr)
            return
        try:
            self.vf = pysam.VariantFile(vcf_path)
            # コンティグ命名 (chr1 か 1 か) を判定
            contigs = list(self.vf.header.contigs)
            self.has_chr = any(c.startswith('chr') for c in contigs) if contigs else True
            self.cache = {}
            print(f'[clinical_sheet] ToMMo lookup enabled: {os.path.basename(vcf_path)}')
        except Exception as e:  # noqa: BLE001
            print(f'[clinical_sheet] WARN: could not open ToMMo VCF: {e}', file=sys.stderr)
            self.vf = None

    @property
    def enabled(self):
        return self.vf is not None

    def _norm_chrom(self, chrom):
        c = str(chrom)
        if self.has_chr and not c.startswith('chr'):
            return 'chr' + c
        if not self.has_chr and c.startswith('chr'):
            return c[3:]
        return c

    def af(self, chrom, pos, ref, alt):
        """該当バリアントの ToMMo AF (文字列)。無ければ ''。"""
        if self.vf is None:
            return ''
        key = (chrom, pos, ref, alt)
        if key in self.cache:
            return self.cache[key]
        result = ''
        c = self._norm_chrom(chrom)
        try:
            for rec in self.vf.fetch(c, pos - 1, pos):
                if rec.pos != pos or rec.ref != ref or not rec.alts:
                    continue
                for i, a in enumerate(rec.alts):
                    if a == alt:
                        af_val = rec.info.get('AF')
                        if af_val is None:
                            break
                        if isinstance(af_val, (tuple, list)):
                            v = af_val[i] if i < len(af_val) else None
                        else:
                            v = af_val
                        if v is not None and v != '.':
                            try:
                                result = f'{float(v):.6g}'
                            except (ValueError, TypeError):
                                result = str(v)
                        break
                if result:
                    break
        except (ValueError, OSError):
            result = ''
        self.cache[key] = result
        return result


# ── フィールド抽出ヘルパ（複数の命名バリアントに対応） ────────────────────────
def first_val(record, keys):
    for k in keys:
        v = record.get(k, '')
        if v not in (None, '', '.'):
            return str(v)
    return ''


def get_cadd(record):
    return first_val(record, ['CADD_phred', 'CADD_PHRED', 'CADD_raw', 'CADD_RAW'])


def get_revel(record):
    return first_val(record, ['REVEL_score', 'REVEL', 'REVEL_rankscore'])


def get_alphamissense_str(record):
    pred = first_val(record, ['AlphaMissense_pred', 'am_class'])
    score = get_alphamissense(record)
    if score > 0 and pred:
        return f'{score:.3f} ({pred})'
    if score > 0:
        return f'{score:.3f}'
    return pred


def get_spliceai_str(record):
    s = get_spliceai_max(record)
    return f'{s:.3f}' if s > 0 else ''


def get_gnomad_af(record):
    return first_val(record, [
        'gnomAD4.1_joint_AF', 'gnomADg_AF', 'gnomAD_genomes_AF', 'gnomADe_AF',
        'gnomAD_exomes_AF', 'gnomAD_AF', 'AF',
    ])


def get_tommo_af_csq(record):
    return first_val(record, ['ToMMo_AF', 'ToMMo_54KJPN_AF', 'tommo_AF', 'jMorp_AF'])


def get_clinvar(record):
    sig = first_val(record, ['ClinVar_CLNSIG', 'CLIN_SIG', 'clinvar_clnsig', 'CLNSIG'])
    dis = first_val(record, ['ClinVar_CLNDN', 'clinvar_trait', 'CLNDN'])
    return sig, dis.replace('_', ' ')


def get_hgmd(record):
    cls = first_val(record, ['HGMD_CLASS', 'HGMDmut_CLASS', 'HGMD'])
    phen = first_val(record, ['HGMD_PHEN', 'HGMD_phenotype']).replace('_', ' ')
    return cls, phen


def get_omim(record):
    omim_id = first_val(record, ['OMIM_id', 'OMIM', 'MIM_number'])
    disease = first_val(record, [
        'Disease_description', 'OMIM_disease', 'Phenotypes',
        'Orphanet_disorder', 'GenCC_disease',
    ]).replace('_', ' ')
    return omim_id, disease


def _norm_moi(s):
    """GenCC/OMIM の継承様式文字列 → AD/AR/XLR/XLD/XL/MT 等に正規化。"""
    if not s or s in ('.', '-'):
        return ''
    out = []
    for p in re.split(r'[;,/]', s):
        p = p.strip().lower()
        if not p:
            continue
        if 'autosomal dominant' in p or p == 'ad':
            out.append('AD')
        elif 'autosomal recessive' in p or p == 'ar':
            out.append('AR')
        elif 'x-linked recessive' in p or p == 'xlr':
            out.append('XLR')
        elif 'x-linked dominant' in p or p == 'xld':
            out.append('XLD')
        elif 'x-linked' in p or p == 'xl':
            out.append('XL')
        elif 'mitochond' in p or p == 'mt':
            out.append('MT')
        elif 'y-linked' in p:
            out.append('YL')
        elif 'digenic' in p:
            out.append('Digenic')
        elif 'somatic' in p:
            out.append('Somatic')
        else:
            out.append(p[:14])
    if not out:
        return ''
    # GenCC は疾患×提出元ごとに1エントリあるため、単純なユニーク羅列だと
    # 少数派の様式が多数派と同格に見える (実例: CHD7 は GenCC 10件中 AD 9件・
    # AR 1件[Omenn症候群の限定的提出] なのに "AD/AR" と表示され、CHARGE=AD の
    # 印象を壊した)。件数の多い順に並べ、混在時のみ件数を付記する。
    counts = {}
    for x in out:
        counts[x] = counts.get(x, 0) + 1
    res = sorted(counts, key=lambda x: (-counts[x], out.index(x)))
    if len(res) == 1:
        return res[0]
    return '/'.join(f'{x}({counts[x]})' for x in res)


def _clean_disease(s):
    """dbNSFP/VEP の疾患名を整形: [MIM:12345] / [recessive?] / DISEASE: 接頭辞を除去。"""
    if not s or s in ('.', '-'):
        return ''
    s = s.replace('DISEASE: ', '').replace('_', ' ')
    s = re.sub(r'\[MIM:\d+\]', '', s)      # [MIM:615120] 等のタグ除去
    s = re.sub(r'\[[^\]]*\]', '', s)       # [recessive?]/[dominant?] 等の注釈除去
    parts, seen = [], set()
    for p in re.split(r'[;]', s):
        p = p.strip()
        if p and p not in seen:
            seen.add(p)
            parts.append(p)
    return '; '.join(parts)


def load_gene_annot(path):
    """dbNSFP_gene → {GENE_UPPER: (gene_mim, pheno_mim, disease, moi)}。
    gene_mim=遺伝子カタログ番号(MIM_id) / pheno_mim=疾患MIM(MIM_phenotype_id, 病名とペア) /
    disease=疾患名(整形済) / moi=継承様式。per-variant VEP の OMIM欠落を遺伝子単位で補完する。"""
    m = {}
    if not path or not os.path.exists(path):
        return m
    opener = gzip.open if path.endswith('.gz') else open
    try:
        with opener(path, 'rt') as fh:
            header = fh.readline().rstrip('\n').split('\t')
            idx = {h: i for i, h in enumerate(header)}
            gi = idx.get('Gene_name')
            gmi = idx.get('MIM_id')
            pi = idx.get('MIM_phenotype_id')
            di = idx.get('MIM_disease')
            gci = idx.get('GenCC_disease_title')   # MIM_disease 欠時のフォールバック病名
            mi = idx.get('GenCC_model_of_inheritance')
            if gi is None:
                return m

            def cell(cols, i):
                v = cols[i].strip() if (i is not None and i < len(cols)) else ''
                return '' if v in ('.', '-') else v
            for line in fh:
                cols = line.rstrip('\n').split('\t')
                if gi >= len(cols):
                    continue
                gene = cols[gi].strip()
                if not gene or gene == '.':
                    continue
                key = gene.upper()
                if key in m:
                    continue
                gene_mim = cell(cols, gmi).strip(';').strip()
                pheno = cell(cols, pi).strip(';').strip()
                # 病名: MIM_disease 優先、欠時は GenCC_disease_title にフォールバック
                disease = _clean_disease(cell(cols, di)) or _clean_disease(cell(cols, gci))
                moi = _norm_moi(cell(cols, mi))
                m[key] = (gene_mim, pheno, disease, moi)
    except OSError:
        pass
    return m


def zygosity(gt):
    if not gt or gt in ('./.', '.|.'):
        return ''
    alleles = [x for x in re.split(r'[/|]', gt) if x not in ('.', '')]
    if not alleles:
        return ''
    uniq = set(alleles)
    if uniq == {'0'}:
        return 'hom-ref'
    if '0' in uniq and len(uniq) > 1:
        return 'het'
    if len(uniq) == 1:
        return 'hom-alt'
    return 'het'


# ── 複数 VCF の統合 (union by chrom:pos:ref:alt, Caller 列) ───────────────────
def parse_and_combine(vcf_specs):
    """vcf_specs = [(label, path), ...] を優先順で統合。
    戻り値: (combined_records[list], samples[list])。各 record に '_callers' set。"""
    combined = {}
    order = []
    samples = []
    for label, path in vcf_specs:
        recs, smp = parse_vcf_pysam(path)
        if smp and not samples:
            samples = smp
        for r in recs:
            key = (r.get('CHROM'), r.get('POS'), r.get('REF'), r.get('ALT'))
            if key in combined:
                combined[key]['_callers'].add(label)
            else:
                r['_callers'] = {label}
                combined[key] = r
                order.append(key)
    return [combined[k] for k in order], samples


def caller_label(callers, caller_order):
    present = [c for c in caller_order if c in callers]
    if len(present) >= 2:
        return 'BOTH'
    return present[0] if present else '/'.join(sorted(callers))


# ── 出力カラム定義 ───────────────────────────────────────────────────────────
HEADERS = [
    'Chr', 'Pos', 'rsID', 'Ref', 'Alt', 'Gene', 'Consequence', 'HGVSc', 'HGVSp',
    'EXON', 'Zygosity', 'Caller',
    'Depth(DP)', 'GQ', 'VAF/AB', 'Qual', 'Filter',
    'CADD', 'REVEL', 'AlphaMissense', 'SpliceAI',
    'gnomAD_AF', 'ToMMo_AF',
    'ClinVar', 'ClinVar_disease', 'HGMD', 'HGMD_phenotype',
    'OMIM', 'OMIM_disease', 'Gene_MIM', 'MOI', 'Name',
]

# セクション帯: (開始col0基点, 終了col, ラベル, 色)
SECTIONS = [
    (0, 11, '基本情報 / Basic', 'FF4472C4'),
    (12, 16, 'QC / Depth', 'FF548235'),
    (17, 20, '有害性予測 / Deleteriousness', 'FFC55A11'),
    (21, 22, '集団頻度 / Frequency', 'FF7030A0'),
    (23, 30, '臨床DB / Clinical DB', 'FFC00000'),
    (31, 31, '変異名 / Name (HGVS)', 'FF404040'),
]


def hgvs_variant_name(gene, hgvsc, hgvsp, chrom='', pos='', ref='', alt='', mane_select='', mane=''):
    """MANE Select 優先の完全HGVS変異名: <transcript>(<Gene>):c.xxx (p.xxx)。
    picked transcript が MANE Select(MANE列=Select)のとき MANE_SELECT(RefSeq NM_)を採用。
    それ以外は HGVSc の転写産物。HGVSc欠時は gene chr:pos ref>alt。"""
    hgvsc = (hgvsc or '').strip()
    hgvsp = (hgvsp or '').strip()
    gene = (gene or '').strip()
    mane_select = (mane_select or '').strip()
    mane = (mane or '').strip()
    tx, c = (hgvsc.split(':', 1) + [''])[:2] if ':' in hgvsc else ('', hgvsc)
    p = hgvsp.split(':', 1)[1] if ':' in hgvsp else hgvsp
    if mane_select not in ('', '.', '-') and 'Select' in mane:
        tx = mane_select
    if tx and c:
        name = f'{tx}({gene}):{c}' if gene else f'{tx}:{c}'
        if p:
            name += f' ({p})'
        return name
    if gene and chrom:
        return f'{gene} {chrom}:{pos}{ref}>{alt}'
    return ''

_CLINVAR_COL = HEADERS.index('ClinVar')


def build_rows(records, samples, caller_order, tommo, gene_annot=None):
    gene_annot = gene_annot or {}
    sample = samples[0] if samples else None
    rows = []
    for r in records:
        gt = r.get(f'{sample}_GT', '') if sample else ''
        dp = r.get(f'{sample}_DP', '') if sample else ''
        gq = r.get(f'{sample}_GQ', '') if sample else ''
        ab = r.get(f'{sample}_AB', '') if sample else ''
        vaf = r.get(f'{sample}_VAF', '') if sample else ''
        clnsig, clndn = get_clinvar(r)
        hgmd_cls, hgmd_phen = get_hgmd(r)
        vep_omim_id, vep_omim_dis = get_omim(r)   # VEP: omim_id は gene MIM, dis は VEP病名
        # OMIM列=疾患MIM(病名とペア), Gene_MIM=遺伝子カタログ番号 に分離。dbNSFP_gene で補完。
        gene_sym = (r.get('SYMBOL', '') or r.get('Gene', '')).strip()
        omim_id = ''           # 疾患(phenotype) MIM
        omim_dis = _clean_disease(vep_omim_dis)
        gene_mim = vep_omim_id  # VEP OMIM_id は遺伝子カタログ番号
        moi = ''
        ga = gene_annot.get(gene_sym.upper()) if gene_sym else None
        if ga:
            g_gene_mim, g_pheno, g_dis, g_moi = ga
            omim_id = g_pheno                      # 疾患MIM (病名と対応)
            if g_dis:
                omim_dis = g_dis                   # dbNSFP 疾患名を優先(整形済)
            if g_gene_mim:
                gene_mim = g_gene_mim              # dbNSFP 遺伝子MIM を優先
            moi = g_moi
        # 疾患MIM はあるが病名がどこにも無い場合は、番号を明示 (名称未収載を可視化)
        if omim_id and not omim_dis:
            first_mim = omim_id.split(';')[0].strip()
            omim_dis = f'OMIM:{first_mim} (名称未収載)'

        # ToMMo: CSQ 優先、無ければ tabix ルックアップで補完
        tommo_af = get_tommo_af_csq(r)
        if not tommo_af and tommo is not None and tommo.enabled:
            tommo_af = tommo.af(r.get('CHROM'), r.get('POS'), r.get('REF'), r.get('ALT'))

        rows.append([
            r.get('CHROM', ''), r.get('POS', ''),
            r.get('ID', '') or r.get('Existing_variation', ''),
            r.get('REF', ''), r.get('ALT', ''),
            r.get('SYMBOL', '') or r.get('Gene', ''),
            r.get('Consequence', ''), r.get('HGVSc', ''), r.get('HGVSp', ''),
            r.get('EXON', ''), zygosity(gt),
            caller_label(r.get('_callers', set()), caller_order),
            dp, gq, vaf or ab, r.get('QUAL', ''), r.get('FILTER', ''),
            get_cadd(r), get_revel(r), get_alphamissense_str(r), get_spliceai_str(r),
            get_gnomad_af(r), tommo_af,
            clnsig, clndn, hgmd_cls, hgmd_phen, omim_id, omim_dis, gene_mim, moi,
            hgvs_variant_name(r.get('SYMBOL', '') or r.get('Gene', ''),
                              r.get('HGVSc', ''), r.get('HGVSp', ''),
                              r.get('CHROM', ''), r.get('POS', ''), r.get('REF', ''), r.get('ALT', ''),
                              r.get('MANE_SELECT', ''), r.get('MANE', '')),
        ])
    return rows


# Excel で数値ソート/フィルタさせる列 (文字列のままだと "9.5" > "23.0" の辞書順になる)
_NUMERIC_HEADERS = {'CADD', 'REVEL', 'SpliceAI', 'gnomAD_AF', 'ToMMo_AF'}


def _coerce_num(val):
    """数値らしい値を float にして返す。変換できなければ元の値のまま。"""
    if isinstance(val, (int, float)) or val in (None, ''):
        return val
    s = str(val).strip()
    for tok in (s, s.split('&')[0], s.split(';')[0], s.split(',')[0]):
        try:
            return float(tok)
        except ValueError:
            continue
    return val


def write_excel(rows, out_path):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    wb = Workbook()
    ws = wb.active
    ws.title = 'Clinical_sheet'

    thin = Side(style='thin', color='FFBFBFBF')
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    for start, end, label, color in SECTIONS:
        c = ws.cell(row=1, column=start + 1, value=label)
        c.fill = PatternFill('solid', fgColor=color)
        c.font = Font(bold=True, color='FFFFFFFF', size=10)
        c.alignment = Alignment(horizontal='center', vertical='center')
        if end > start:
            ws.merge_cells(start_row=1, start_column=start + 1, end_row=1, end_column=end + 1)

    header_fill = PatternFill('solid', fgColor='FF305496')
    for j, h in enumerate(HEADERS, start=1):
        c = ws.cell(row=2, column=j, value=h)
        c.fill = header_fill
        c.font = Font(bold=True, color='FFFFFFFF', size=10)
        c.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
        c.border = border

    plp_fill = PatternFill('solid', fgColor='FFF8CBAD')
    both_font = Font(bold=True, color='FF548235')
    caller_col = HEADERS.index('Caller') + 1
    numeric_cols = {HEADERS.index(h) + 1 for h in _NUMERIC_HEADERS if h in HEADERS}
    for i, row in enumerate(rows, start=3):
        clinvar_val = str(row[_CLINVAR_COL]).lower()
        is_plp = 'pathogenic' in clinvar_val and 'conflicting' not in clinvar_val
        for j, val in enumerate(row, start=1):
            if j in numeric_cols:
                val = _coerce_num(val)
            c = ws.cell(row=i, column=j, value=val)
            c.border = border
            c.alignment = Alignment(vertical='center')
            if is_plp:
                c.fill = plp_fill
            if j == caller_col and val == 'BOTH':
                c.font = both_font

    ws.freeze_panes = 'A3'
    ws.auto_filter.ref = f'A2:{get_column_letter(len(HEADERS))}{max(2, len(rows) + 2)}'

    widths = {
        'Chr': 6, 'Pos': 11, 'rsID': 13, 'Ref': 8, 'Alt': 8, 'Gene': 12,
        'Consequence': 20, 'HGVSc': 22, 'HGVSp': 20, 'EXON': 7, 'Zygosity': 9,
        'Caller': 8, 'Depth(DP)': 9, 'GQ': 6, 'VAF/AB': 9, 'Qual': 8, 'Filter': 10,
        'CADD': 7, 'REVEL': 7, 'AlphaMissense': 16, 'SpliceAI': 9,
        'gnomAD_AF': 11, 'ToMMo_AF': 11,
        'ClinVar': 18, 'ClinVar_disease': 28, 'HGMD': 7, 'HGMD_phenotype': 24,
        'OMIM': 9, 'OMIM_disease': 30, 'Gene_MIM': 10, 'MOI': 8, 'Name': 42,
    }
    for j, h in enumerate(HEADERS, start=1):
        ws.column_dimensions[get_column_letter(j)].width = widths.get(h, 12)
    ws.row_dimensions[2].height = 30

    wb.save(out_path)


def parse_vcf_arg(spec):
    """'DV=/path/file.vcf.gz' -> ('DV', '/path/...'). ラベル省略時はファイル名から推定。"""
    if '=' in spec:
        label, path = spec.split('=', 1)
        return label.strip(), path.strip()
    name = os.path.basename(spec).lower()
    if 'gatk' in name:
        label = 'GATK'
    elif '_dv' in name or 'deepvariant' in name or 'dv_' in name:
        label = 'DV'
    else:
        label = 'SNV'
    return label, spec


def main():
    ap = argparse.ArgumentParser(
        description='Generate a simplified Clinical_sheet Excel from VEP-annotated VCF(s) '
                    '(exon +/-10bp; DV+GATK combine; ToMMo AF fill).')
    ap.add_argument('legacy_input', nargs='?', help='(legacy) single VEP VCF')
    ap.add_argument('legacy_output', nargs='?', help='(legacy) output .xlsx')
    ap.add_argument('--vcf', action='append', default=[], metavar='LABEL=PATH',
                    help='VEP VCF with caller label, repeatable (e.g. --vcf DV=a.vcf.gz)')
    ap.add_argument('--out', help='output Clinical_sheet .xlsx')
    ap.add_argument('--tommo-vcf', default='', help='ToMMo 61KJPN VCF for AF lookup (bgzip+tbi)')
    ap.add_argument('--gene-annot', default='', help='dbNSFP_gene (gz可): 遺伝子単位で '
                    'OMIM(MIM_phenotype_id/MIM_disease) と MOI(GenCC_model_of_inheritance) を補完')
    ap.add_argument('--pad', type=int, default=10, help='intronic padding around exons in bp')
    args = ap.parse_args()

    # 入力 VCF 群 & 出力パスの解決（新旧インタフェース両対応）
    vcf_specs = [parse_vcf_arg(s) for s in args.vcf]
    out_path = args.out
    if args.legacy_input and not vcf_specs:
        vcf_specs = [parse_vcf_arg(args.legacy_input)]
    if not out_path and args.legacy_output:
        out_path = args.legacy_output
    if not vcf_specs or not out_path:
        ap.error('need at least one --vcf (or legacy input) and an --out (or legacy output)')

    caller_order = [label for label, _ in vcf_specs]
    print(f'[clinical_sheet] inputs: {[f"{l}:{os.path.basename(p)}" for l, p in vcf_specs]}')

    records, samples = parse_and_combine(vcf_specs)
    print(f'[clinical_sheet] combined unique variants: {len(records)} | samples: {samples}')

    kept = [r for r in records if is_exon_pm10(r, pad=args.pad)]
    print(f'[clinical_sheet] exon +/-{args.pad}bp variants: {len(kept)} '
          f'({len(records) - len(kept)} filtered out)')

    tommo = ToMMoLookup(args.tommo_vcf) if args.tommo_vcf else None
    gene_annot = load_gene_annot(args.gene_annot)
    if gene_annot:
        print(f'[clinical_sheet] gene annot (OMIM/MOI) loaded: {len(gene_annot)} genes')
    rows = build_rows(kept, samples, caller_order, tommo, gene_annot)
    if tommo is not None and tommo.enabled:
        filled = sum(1 for r in rows if r[HEADERS.index('ToMMo_AF')])
        print(f'[clinical_sheet] ToMMo_AF populated: {filled}/{len(rows)} rows')
    if gene_annot:
        n_omim = sum(1 for r in rows if r[HEADERS.index('OMIM_disease')])
        n_moi = sum(1 for r in rows if r[HEADERS.index('MOI')])
        print(f'[clinical_sheet] OMIM_disease: {n_omim}/{len(rows)}  MOI: {n_moi}/{len(rows)} rows')

    write_excel(rows, out_path)
    print(f'[clinical_sheet] wrote {out_path} ({len(rows)} rows x {len(HEADERS)} columns)')


if __name__ == '__main__':
    main()
