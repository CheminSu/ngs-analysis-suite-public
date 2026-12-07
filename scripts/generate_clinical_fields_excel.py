#!/usr/bin/env python3
"""
Clinical Fields Excel Generator
================================
VEPアノテーション済みExcelから臨床必須フィールドを抽出し、
ソート済みタブ付きExcelを生成。

出力シート:
  1. All Variants (全バリアント - 臨床フィールドのみ)
  2. ClinVar P/LP (ClinVar Pathogenic/Likely Pathogenic)
  3. HGMD DM (HGMD Disease-causing Mutation)
  4. SpliceAI >= 0.5
  5. REVEL >= 0.5
  6. CADD >= 20
  7. AlphaMissense >= 0.564

使い方:
  python3 generate_clinical_fields_excel.py \\
      --input joint_dv.xlsx \\
      --output clinical_fields.xlsx \\
      --sample-name SAMPLE001
"""

import argparse
import os
import re
import sys
import subprocess

def safe_float(val, default=None):
    if val is None or val == '' or val == '.' or val == '-':
        return default
    try:
        return float(val)
    except (ValueError, TypeError):
        return default

def safe_int(val, default=None):
    """Coerce to int (preserves None for missing). Used for count fields like
    gnomAD_Hom / ToMMo_Hom that arrive as strings from VCF parsing."""
    if val is None or val == '' or val == '.' or val == '-':
        return default
    try:
        f = float(val)
        return int(f) if f == int(f) else f
    except (ValueError, TypeError):
        return default

def fix_url_encoding(val):
    """Fix URL-encoded characters like %2C -> , and %28 -> ("""
    if val is None:
        return val
    s = str(val)
    if '%' in s:
        try:
            from urllib.parse import unquote
            s = unquote(s)
        except ImportError:
            s = s.replace('%2C', ',').replace('%28', '(').replace('%29', ')')
    # Remove surrounding quotes
    if s.startswith('"') and s.endswith('"'):
        s = s[1:-1]
    # Replace underscores with spaces for readability
    s = s.replace('_', ' ')
    return s

def fix_hgvsp(val):
    """Fix HGVSp encoding issues: ? -> Ter, %3D -> =, %2C -> ,"""
    if val is None:
        return val
    s = str(val)
    # URL decode: %3D -> =, %2C -> ,
    if '%' in s:
        try:
            from urllib.parse import unquote
            s = unquote(s)
        except ImportError:
            s = s.replace('%3D', '=').replace('%2C', ',')
    # p.Ser2? -> p.Ser2Ter (? means stop codon)
    if s.endswith('?'):
        s = s[:-1] + 'Ter'
    return s

def safe_str(val, default=''):
    if val is None:
        return default
    return str(val).strip()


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
    # HGVS 座標が MANE Select 転写産物上のとき、表記を RefSeq MANE(NM_) に置換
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


def popeve_interp(s):
    """Tiered reading of popEVE_score (MORE NEGATIVE = more harmful). popEVE
    measures evolutionary constraint + population harmfulness, NOT pathogenicity
    per se, so it can diverge from ClinVar P/LP — always combine with REVEL,
    AlphaMissense, inheritance mode and phenotype match. Tiers (clinical view):
      >0 ignore · 0..-2 auxiliary · -2..-4 PP3-supporting · -4..-5 strong ·
      -5..-6 priority candidate · <-6 very strong candidate."""
    if s is None or s == 0:
        return ''
    if s > 0:
        return 'ignore (>0)'
    if s > -2:
        return 'auxiliary (0..-2)'
    if s > -4:
        return 'PP3_supporting (-2..-4)'
    if s > -5:
        return 'strong (-4..-5)'
    if s > -6:
        return 'priority (-5..-6)'
    return 'very_strong (<-6)'


# Genes where the variant MECHANISM (GoF / LoF / DN) selects DIFFERENT diseases.
# A single "gene → canonical disease" lookup is therefore insufficient. Curated
# from well-established gene-mechanism-disease relationships. The inferred
# Gene_Mechanism is a heuristic (pLI/Aloft/MisFit), so the note below is a REVIEW
# PROMPT to check mechanism↔disease consistency, not a definitive re-diagnosis.
MECHANISM_DIVERGENT_GENES = {
    'SCN1A':   {'LoF': 'Dravet syndrome / DEE6 (LoF)', 'GoF': 'Familial hemiplegic migraine 3 / early DEE (GoF)'},
    'SCN2A':   {'LoF': 'Autism / benign familial seizures (LoF)', 'GoF': 'Early-infantile DEE11 (GoF)'},
    'SCN8A':   {'LoF': 'Intellectual disability (LoF)', 'GoF': 'DEE13 (GoF)'},
    'KCNQ2':   {'LoF': 'Benign familial neonatal seizures (LoF)', 'DN': 'DEE7 (DN / severe)'},
    'KCNT1':   {'GoF': 'EIMFS / ADNFLE (GoF)'},
    'CACNA1A': {'LoF': 'Episodic ataxia 2 / SCA6 (LoF)', 'GoF': 'Familial hemiplegic migraine 1 / DEE42 (GoF)'},
    'GRIN2A':  {'LoF': 'Epilepsy-aphasia spectrum (LoF)', 'GoF': 'Severe epileptic encephalopathy (GoF)'},
    'GRIN2B':  {'LoF': 'Intellectual disability (LoF)', 'GoF': 'DEE27 (GoF)'},
    'RYR1':    {'LoF': 'Recessive congenital myopathy (LoF)', 'GoF': 'Malignant hyperthermia / central core (GoF/DN)'},
    'LMNA':    {'LoF': 'Cardiomyopathy / muscular dystrophy (LoF)', 'DN': 'Progeria / lipodystrophy (DN missense)'},
    'GFAP':    {'GoF': 'Alexander disease (toxic gain)'},
    'FGFR3':   {'GoF': 'Achondroplasia / thanatophoric dysplasia (GoF)'},
    'PTPN11':  {'GoF': 'Noonan syndrome (GoF)', 'LoF': 'Metachondromatosis (LoF)'},
    'RET':     {'GoF': 'MEN2 / medullary thyroid ca (GoF)', 'LoF': 'Hirschsprung disease (LoF)'},
    'KIT':     {'GoF': 'GIST / mastocytosis (GoF)', 'LoF': 'Piebaldism (LoF)'},
    'STXBP1':  {'LoF': 'DEE4 (haploinsufficiency)'},
    'CACNA1C': {'GoF': 'Timothy syndrome (GoF)'},
    'KCNH2':   {'LoF': 'Long QT 2 (LoF)', 'GoF': 'Short QT 1 (GoF)'},
    'KCNQ1':   {'LoF': 'Long QT 1 (LoF)', 'GoF': 'Short QT 2 / atrial fibrillation (GoF)'},
    'SCN5A':   {'LoF': 'Brugada / conduction disease (LoF)', 'GoF': 'Long QT 3 (GoF)'},
}


def zygosity_from_gt(gt, chrom='', sex=''):
    """Variant-level observed zygosity from GT — the variant-level complement of
    the gene-level MOI (AD/AR/XL). Het / Hom / Hemizygous (chrX/Y in males or a
    single-allele call)."""
    if not gt:
        return ''
    s = str(gt).strip().replace('|', '/')
    alleles = [a for a in s.split('/') if a not in ('.', '')]
    if not alleles:
        return ''
    nonref = [a for a in alleles if a != '0']
    chrom = str(chrom).replace('chr', '').upper()
    is_sex = chrom in ('X', 'Y')
    if len(alleles) == 1:                      # single-allele call (hemizygous)
        return 'Hemizygous' if nonref else 'Ref'
    if not nonref:
        return 'Ref'
    if len(set(alleles)) == 1:                 # 1/1
        if is_sex and str(sex).lower().startswith('m'):
            return 'Hemizygous'
        return 'Homozygous'
    return 'Heterozygous'                       # 0/1


def classify_inheritance_mechanism(zygosity, mech_variant, mech_gene, moi,
                                   is_truncating, is_missense):
    """For a VARIANT, synthesize zygosity + variant mechanism + gene dosage + gene
    MOI into the likely OPERATIVE (inheritance × mechanism) class. This is how a
    dual-mode (AD/AR) gene is resolved per variant:

      GoF / DN (missense)                              → AD (1 allele dominant)
      LoF (truncating) + haploinsufficient gene + het  → AD-LoF (haploinsufficiency)
      LoF (truncating) + LoF-tolerant gene + biallelic → AR-LoF
      LoF (truncating) + LoF-tolerant gene + het       → AR carrier (needs 2nd hit)

    Returns '' when undetermined (e.g. missense of unknown mechanism)."""
    mv, mg, moi = (mech_variant or ''), (mech_gene or ''), (moi or '')
    biallelic = zygosity in ('Homozygous', 'Hemizygous')
    het = zygosity == 'Heterozygous'
    gene_hi = ('LoF-intolerant' in mg) or ('haploinsuff' in mg)
    gene_gof = 'GoF/DN-gene' in mg
    var_dn = 'DN(MisFit)' in mv                 # specific dominant-negative call
    var_gofdn_ambig = 'GoF/DN' in mv            # ambiguous gain / dominant-negative
    var_lof = is_truncating or 'LoF(truncating)' in mv

    if var_dn:
        return f'AD-DN ({zygosity or "het"} missense; dominant-negative)'
    if var_gofdn_ambig or (is_missense and gene_gof and not var_lof):
        return f'AD-GoF/DN ({zygosity or "het"} missense; dominant gain/DN — confirm)'
    if var_lof:
        if gene_hi:
            return ('AD-LoF biallelic (haploinsuff; severe)' if biallelic
                    else 'AD-LoF (haploinsufficiency; 1 allele sufficient)')
        if biallelic:
            return 'AR-LoF (biallelic loss)'
        if het:
            return ('AR carrier (het LoF; needs 2nd hit)' if 'AR' in moi
                    else 'het LoF (gene LoF-tolerant; check dosage/2nd hit)')
    if is_missense:
        if biallelic and 'AR' in moi:
            return 'AR-missense (biallelic; likely hypomorphic LoF)'
        if het and 'AD' in moi:
            return 'AD-missense (het; mechanism uncertain: GoF/DN vs LoF)'
    return ''


def mechanism_disease_note(gene, gene_mechanism):
    """Review prompt for mechanism-divergent genes: map the inferred GoF/LoF/DN
    to the mechanism-appropriate disease (or list options when undetermined)."""
    md = MECHANISM_DIVERGENT_GENES.get((gene or '').upper())
    if not md:
        return ''
    mech = gene_mechanism or ''
    inferred = ('GoF' if 'GoF' in mech else 'DN' if 'DN' in mech
                else 'LoF' if 'LoF' in mech else '')
    if inferred and md.get(inferred):
        return f'mechanism-divergent gene; inferred {inferred} → {md[inferred]}'
    opts = '; '.join(f'{k}:{v}' for k, v in md.items())
    return f'mechanism-divergent gene (disease depends on GoF/LoF/DN): {opts}'


def _gt_alleles(gt):
    """Normalize a VCF GT string to (alleles_set, n_alt, called).
    Examples: '0/1' -> ({'0','1'}, 1, True), './.' -> (set(), 0, False),
              '1|1' -> ({'1'}, 2, True), '1' -> ({'1'}, 1, True) (hemizygous).
    Treats any non-zero allele as ALT (multi-allelic safe)."""
    if gt is None:
        return set(), 0, False
    s = str(gt).strip()
    if not s or s in {'.', './.', '.|.', './/.'}:
        return set(), 0, False
    parts = s.replace('|', '/').split('/')
    alleles = {p for p in parts if p != '.'}
    if not alleles:
        return set(), 0, False
    n_alt = sum(1 for p in parts if p not in ('.', '0'))
    return alleles, n_alt, True


def _classify_ab_flag(gt, ab):
    """Quality screen on Allele Balance vs. called genotype.
    Returns one of:
      ''               — OK / no signal
      LOW_AB_het       — called het but AB < 0.30 (artifact/mosaic suspect)
      HIGH_AB_het      — called het but AB > 0.70 (allele dropout / strand bias)
      PARTIAL_HOM      — called hom-alt but AB < 0.85 (likely false hom)
      HIDDEN_ALT       — called hom-ref but AB > 0.10 (parent may be a hidden carrier)
    Empty when GT or AB is missing — keeps shutter from blocking screening on
    legitimately uncalled rows.
    """
    if gt is None or ab is None:
        return ''
    gt_s = str(gt).strip()
    if not gt_s or gt_s in {'.', './.', '.|.'}:
        return ''
    try:
        ab_f = float(ab)
    except (ValueError, TypeError):
        return ''
    norm = gt_s.replace('|', '/')
    alts = sum(1 for p in norm.split('/') if p not in ('0', '.'))
    refs = sum(1 for p in norm.split('/') if p == '0')
    is_het = alts == 1 and refs == 1
    is_hom_alt = alts >= 2 and refs == 0
    is_hom_ref = refs >= 2 and alts == 0
    if is_het:
        if ab_f < 0.30:
            return 'LOW_AB_het'
        if ab_f > 0.70:
            return 'HIGH_AB_het'
        return ''
    if is_hom_alt and ab_f < 0.85:
        return 'PARTIAL_HOM'
    if is_hom_ref and ab_f > 0.10:
        return 'HIDDEN_ALT'
    return ''


def _classify_trio_inheritance(proband_gt, father_gt, mother_gt, chrom=None):
    """Classify trio segregation. Returns one of:
       De_novo | Paternal | Maternal | Biparental | AR_Hom | Hemi_Paternal |
       Hemi_Maternal | Mendel_Error | Not_in_proband | Uncalled.
    chrX hemizygous calls in males show as '1' or '1/1' depending on caller —
    both are accepted."""
    p_al, p_alt, p_called = _gt_alleles(proband_gt)
    f_al, f_alt, f_called = _gt_alleles(father_gt)
    m_al, m_alt, m_called = _gt_alleles(mother_gt)

    if not p_called:
        return 'Uncalled'
    if p_alt == 0:
        return 'Not_in_proband'

    # Both parents called → segregation analysis
    if f_called and m_called:
        f_has = f_alt > 0
        m_has = m_alt > 0
        if not f_has and not m_has:
            return 'De_novo'
        if p_alt >= 2:  # proband hom-alt
            # Both parents must carry ALT for true biparental AR
            if f_has and m_has:
                return 'AR_Hom'
            return 'Mendel_Error'
        # proband het
        if f_has and not m_has:
            return 'Paternal'
        if m_has and not f_has:
            return 'Maternal'
        return 'Biparental'

    # Hemizygous-style call when only one parent is informative
    if f_called and not m_called:
        return 'Hemi_Paternal' if f_alt > 0 else 'De_novo?'
    if m_called and not f_called:
        return 'Hemi_Maternal' if m_alt > 0 else 'De_novo?'
    return 'Uncalled'


# ── MOI integrity helpers ──────────────────────────────────────────────
_MOI_VALID = {'AD', 'AR', 'XL', 'XLR', 'XLD', 'MT', 'YL'}


def _moi_from_human_pheno(pheno):
    """Extract MOI tokens from HPO Human_Pheno text.

    HPO terms used in upstream VEP annotation:
      'Autosomal dominant inheritance'   → AD
      'Autosomal recessive inheritance'  → AR
      'X-linked dominant inheritance'    → XLD + XL
      'X-linked recessive inheritance'   → XLR + XL
      'X-linked inheritance'             → XL
      'Mitochondrial inheritance'        → MT
      'Y-linked inheritance'             → YL
    """
    if not pheno:
        return set()
    p = str(pheno)
    out = set()
    if 'Autosomal dominant inheritance' in p: out.add('AD')
    if 'Autosomal recessive inheritance' in p: out.add('AR')
    if 'X-linked dominant inheritance' in p: out.add('XLD'); out.add('XL')
    if 'X-linked recessive inheritance' in p: out.add('XLR'); out.add('XL')
    if 'X-linked inheritance' in p and 'X-linked dominant' not in p and 'X-linked recessive' not in p:
        out.add('XL')
    if 'Mitochondrial inheritance' in p: out.add('MT')
    if 'Y-linked inheritance' in p: out.add('YL')
    return out


def _moi_from_disease_tag(disease):
    """Parse [dominant?] / [recessive?] / [X-linked?] tags from Disease string."""
    if not disease:
        return set()
    d = str(disease).lower()
    out = set()
    if '[dominant' in d: out.add('AD')
    if '[recessive' in d: out.add('AR')
    if '[x-linked' in d or '[xl' in d: out.add('XL')
    return out


def _expand_moi_tokens(raw_moi):
    """Split a raw MOI string into canonical token set."""
    import re
    tokens = re.split(r'[/,|;\s]+', str(raw_moi or ''))
    return {t.strip() for t in tokens if t.strip() in _MOI_VALID}


_OMIM_MOI_COUNTS = None
_GENEMAP2_PATHS = [
    os.path.expanduser('~/NGS/tools/RankVar/database/genemap2_mim.txt'),
    os.path.expanduser('~/tools/RankVar/database/genemap2_mim.txt'),
]


def _omim_moi_counts():
    """最新OMIM genemap2 から {GENE: {MOIトークン: 疾患エントリ数}} を1回だけ構築。

    genemap2 の Phenotypes 列は疾患ごとに 'Name, MIM (3), Autosomal recessive'
    形式で遺伝形式を持つ。疾患エントリ単位で AD/AR/XL... を数えることで、
    MOI 表示に件数を付けられる（例: AGRN は OMIM 上 AR 1疾患のみ → AR(1)。
    GenCC/HPO 由来の AD 併記が OMIM 裏付けゼロであることが件数で見える）。"""
    global _OMIM_MOI_COUNTS
    if _OMIM_MOI_COUNTS is not None:
        return _OMIM_MOI_COUNTS
    _OMIM_MOI_COUNTS = {}
    path = next((p for p in _GENEMAP2_PATHS if os.path.exists(p)), None)
    if not path:
        return _OMIM_MOI_COUNTS
    try:
        with open(path) as f:
            header = f.readline().rstrip('\n').split('\t')
            try:
                gi = header.index('Approved Gene Symbol')
                pi = header.index('Phenotypes')
            except ValueError:
                return _OMIM_MOI_COUNTS
            for line in f:
                parts = line.rstrip('\n').split('\t')
                if len(parts) <= max(gi, pi):
                    continue
                gene = parts[gi].strip().upper()
                pheno = parts[pi]
                if not gene or not pheno:
                    continue
                d = _OMIM_MOI_COUNTS.setdefault(gene, {})
                # 疾患エントリは '; ' 区切り。各エントリ内の遺伝形式語を数える
                for ent in pheno.split(';'):
                    el = ent.lower()
                    toks = set()
                    if 'x-linked recessive' in el:
                        toks.add('XLR')
                    elif 'x-linked dominant' in el:
                        toks.add('XLD')
                    elif 'x-linked' in el:
                        toks.add('XL')
                    if 'autosomal dominant' in el:
                        toks.add('AD')
                    if 'autosomal recessive' in el:
                        toks.add('AR')
                    if 'mitochondrial' in el:
                        toks.add('MT')
                    if 'y-linked' in el:
                        toks.add('YL')
                    for t in toks:
                        d[t] = d.get(t, 0) + 1
    except Exception:
        pass
    return _OMIM_MOI_COUNTS


def moi_with_omim_counts(moi_str, gene):
    """MOI 表示文字列の各トークンに最新OMIMの疾患エントリ数を付与する。

    例: 'AD/AR' + AGRN(OMIMはAR1件のみ) → 'AR(1)/AD(0)'
    OMIM件数の多い順に並べ替える（0件トークンは末尾＝OMIM裏付けなしが一目で分かる）。
    genemap2 に載らない遺伝子はそのまま返す。"""
    if not moi_str or not gene:
        return moi_str
    counts = _omim_moi_counts().get(str(gene).strip().upper())
    if not counts:
        return moi_str
    toks = [t for t in re.split(r'[/|,;\s]+', str(moi_str)) if t]
    toks = [re.sub(r'\(\d+\)$', '', t) for t in toks]           # 既存の(件数)は剥がす
    toks = [t for t in toks if t in _MOI_VALID]
    if not toks:
        return moi_str
    toks = sorted(set(toks), key=lambda t: (-counts.get(t, 0), t))
    return '/'.join(f'{t}({counts.get(t, 0)})' for t in toks)


def _moi_from_inheritance_text(text):
    """Parse a free-form inheritance string (OMIM/GenCC) → MOI tokens.

    Treats the literal string 'unknown' (case-insensitive) as no signal so
    GenCC entries with model_of_inheritance='Unknown' do not mask a curated
    fallback. Empty or 'unknown' strings return an empty set."""
    if not text:
        return set()
    t = str(text).lower().replace('_', ' ').replace(',', ';').strip()
    if not t or t == 'unknown' or t == 'na' or t == '.':
        return set()
    out = set()
    has_xl = 'x linked' in t or 'x-linked' in t
    if 'dominant' in t and not has_xl: out.add('AD')
    if 'recessive' in t and not has_xl: out.add('AR')
    if has_xl:
        if 'recessive' in t: out.add('XLR'); out.add('XL')
        elif 'dominant' in t: out.add('XLD'); out.add('XL')
        else: out.add('XL')
    if 'mitochondrial' in t: out.add('MT')
    if 'y linked' in t or 'y-linked' in t: out.add('YL')
    return out


# Curated fallback table loaded once; used when OMIM/GenCC are missing or
# 'Unknown'. See data/curated_moi.tsv for the source list.
_CURATED_MOI_PATH = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), 'data', 'curated_moi.tsv')
_CURATED_MOI_CACHE = None

def _load_curated_moi():
    global _CURATED_MOI_CACHE
    if _CURATED_MOI_CACHE is not None:
        return _CURATED_MOI_CACHE
    table = {}
    if os.path.exists(_CURATED_MOI_PATH):
        with open(_CURATED_MOI_PATH) as f:
            for line in f:
                line = line.rstrip('\n')
                if not line or line.startswith('#') or line.startswith('Gene\t'):
                    continue
                parts = line.split('\t')
                if len(parts) < 2: continue
                gene, moi = parts[0].strip(), parts[1].strip()
                if not gene or not moi: continue
                tokens = {t for t in moi.replace(' ', '').split('/') if t in _MOI_VALID}
                if tokens:
                    table[gene] = tokens
    _CURATED_MOI_CACHE = table
    return table

def _moi_from_curated_table(gene):
    if not gene:
        return set()
    return _load_curated_moi().get(gene, set())


def compute_moi_full(raw_moi, human_pheno, disease,
                     omim_inheritance='', gencc_inheritance='',
                     source='curated', gene=''):
    """Compute MOI_full with a tiered fallback.

    The fundamental concern with HPO term aggregation (Human_Pheno) is that
    dbNSFP_gene unions HPO terms across every phenotype the gene is
    co-mentioned in — turning dominant-only / recessive-only genes into
    spurious dual-mode (e.g. LAMA1 = AR per OMIM, but HPO_name picks up
    "Autosomal dominant inheritance" from co-cited phenotypes).

    Tier 1 — curated (preferred):
      'omim'    — OMIM (MIM_inheritance) only
      'gencc'   — GenCC (GenCC_model_of_inheritance) only
      'curated' — OMIM ∪ GenCC (default)

    Tier 2 — raw MOI + Disease tag ([dominant?]/[recessive?]) when Tier 1
      empty. These come from non-HPO annotations and are reasonably specific.

    Tier 3 — HPO-derived tokens, ONLY when both Tier 1 and Tier 2 produced
      nothing. This is the contamination-prone path, used as last-resort
      to avoid leaving a gene with zero MOI signal (e.g. ADRB3, where OMIM/
      GenCC are blank but HPO carries 'Autosomal recessive/dominant
      inheritance'). Caller can detect this case via check_moi_consistency
      returning 'HPO_only'.

    Returns a slash-joined sorted token string (e.g. 'AD/AR').
    """
    if source == 'omim':
        curated = _moi_from_inheritance_text(omim_inheritance)
    elif source == 'gencc':
        curated = _moi_from_inheritance_text(gencc_inheritance)
    else:  # 'curated' (both)
        curated = _moi_from_inheritance_text(omim_inheritance) \
                | _moi_from_inheritance_text(gencc_inheritance)

    if curated:
        return '/'.join(sorted(curated))

    # Tier 1.5: curated fallback table (high-confidence well-known disease genes)
    # for cases where OMIM/GenCC are missing or 'Unknown' in the source VCF.
    table_tokens = _moi_from_curated_table(gene)
    if table_tokens:
        return '/'.join(sorted(table_tokens))

    # Tier 2: raw MOI + disease tag (no HPO yet)
    tokens = _expand_moi_tokens(raw_moi) | _moi_from_disease_tag(disease)
    if tokens:
        return '/'.join(sorted(tokens))

    # Tier 3: HPO-only fallback. Used when no curated/raw/tag source has any
    # inheritance signal at all. Less specific (HPO co-citation contamination)
    # but better than empty for genes without OMIM/GenCC entries.
    hpo_tokens = _moi_from_human_pheno(human_pheno)
    return '/'.join(sorted(hpo_tokens)) if hpo_tokens else ''


def check_moi_consistency(raw_moi, moi_full, human_pheno, disease):
    """Return (warning_level, reason) for MOI/MOI_full pair.

    Levels:
      ''         — consistent (raw ⊆ full, both non-empty, sources agree)
      'INFO'     — raw is subset of full (single mode of dual-mode gene; expected)
      'WARN'     — raw not in full / disease tag conflicts with raw
      'MISSING'  — raw empty but evidence exists in HPO/Disease (legacy; remains
                   for cases where the HPO-only fallback also yielded nothing)
      'HPO_only' — raw + curated empty; MOI_full populated solely from HPO
                   (low-confidence; contamination-prone)
    """
    raw_tokens = _expand_moi_tokens(raw_moi)
    full_tokens = set(t for t in moi_full.split('/') if t)
    pheno_tokens = _moi_from_human_pheno(human_pheno)
    tag_tokens = _moi_from_disease_tag(disease)

    # HPO-only fallback engaged: raw empty, no curated/tag evidence, MOI_full
    # is therefore HPO-derived. Flag explicitly so reviewers see the source.
    if not raw_tokens and not tag_tokens and full_tokens and full_tokens == pheno_tokens:
        return 'HPO_only', f'MOI_full from HPO terms only (no OMIM/GenCC/tag): {sorted(full_tokens)}'

    if not raw_tokens and (pheno_tokens or tag_tokens) and not full_tokens:
        return 'MISSING', f'raw MOI empty but HPO/tag evidence: {sorted(pheno_tokens | tag_tokens)}'

    if not raw_tokens and not full_tokens:
        return '', ''

    # raw not in full means raw cites a mode that no other source supports
    extra_in_raw = raw_tokens - full_tokens
    if extra_in_raw:
        return 'WARN', f'raw MOI {sorted(raw_tokens)} not supported by HPO/tag {sorted(full_tokens)}'

    # disease tag conflict (e.g. raw=AD but tag says only [recessive?])
    if tag_tokens and not (raw_tokens & tag_tokens):
        return 'WARN', f'raw MOI {sorted(raw_tokens)} conflicts with Disease tag {sorted(tag_tokens)}'

    # Normal case: raw is single mode of a dual-mode gene
    if len(full_tokens) > len(raw_tokens):
        return 'INFO', f'dual-mode gene: full={sorted(full_tokens)}, raw={sorted(raw_tokens)}'
    return '', ''


def main():
    parser = argparse.ArgumentParser(description='Clinical Fields Excel Generator')
    parser.add_argument('--input', required=True, help='VEP annotated Excel (.xlsx)')
    parser.add_argument('--input-gatk', help='GATK annotated Excel for DV/GATK merge')
    parser.add_argument('--output', required=True, help='Output clinical Excel')
    parser.add_argument('--sample-name', default='SAMPLE')
    parser.add_argument('--father-sample', default='',
                        help='Father sample ID (trio mode). Adds Father_GT/DP/AB/GQ columns. '
                             'Auto-detected from --ped if provided.')
    parser.add_argument('--mother-sample', default='',
                        help='Mother sample ID (trio mode). Adds Mother_GT/DP/AB/GQ columns. '
                             'Auto-detected from --ped if provided.')
    parser.add_argument('--ped', default='',
                        help='PED file for trio mode. Proband = row with both parents non-zero and affected=2; '
                             'father/mother taken from same row.')
    parser.add_argument('--moi-source', choices=['omim', 'gencc', 'curated'],
                        default='curated',
                        help='Source for MOI_full: omim (MIM_inheritance), '
                             'gencc (GenCC_model_of_inheritance), or curated (both, default). '
                             'HPO terms are never used.')
    parser.add_argument('--patient-onset', default='',
                        help='Patient age of onset. Accepts HPO id (HP:0003593), '
                             'a clinical bucket label (neonatal/infantile/childhood/'
                             'juvenile/adult/late), or a numeric age with unit '
                             '("21d", "3 months", "5y"). Empty = no patient onset, '
                             'so disease onset is recorded but no onset_match is computed.')
    parser.add_argument('--phenotype-context', default='',
                        help='Comma-separated keywords describing the patient/panel '
                             'clinical context (e.g. "developmental,neuro,intellectual,'
                             'autism"). When a gene maps to multiple diseases (e.g. GenCC '
                             'lists both "immunodeficiency disease" and "autism spectrum '
                             'disorder" for TAOK2), diseases matching these keywords are '
                             'surfaced first. Empty = no reordering (all diseases kept, '
                             'source order preserved). Falls back to the '
                             'PHENOTYPE_CONTEXT environment variable when unset.')
    args = parser.parse_args()

    # Patient/panel phenotype context for multi-disease genes. Lower-cased keyword
    # set; matching disease titles are listed first so the clinically relevant
    # association (not an arbitrary first GenCC entry) leads. Safe default: empty
    # set => no reordering, every disease title is still retained.
    _phenotype_context = {
        t.strip().lower()
        for t in (args.phenotype_context or os.environ.get('PHENOTYPE_CONTEXT', '')).split(',')
        if t.strip()
    }
    if _phenotype_context:
        print(f"  Phenotype context (multi-disease priority): {sorted(_phenotype_context)}")

    # Resolve patient onset once. Failure is non-fatal — we just leave the
    # patient_onset column blank. The disease onset is still recorded.
    try:
        from ontology.onset_axis import (
            parse_patient_onset, extract_disease_onset, onset_match,
            onset_label, ONSET_TERMS,
        )
        _patient_onset_hp = parse_patient_onset(args.patient_onset)
        _patient_onset_label = onset_label(_patient_onset_hp) if _patient_onset_hp else ''
        if args.patient_onset and not _patient_onset_hp:
            print(f"  WARN: --patient-onset {args.patient_onset!r} not parseable; ignoring")
        elif _patient_onset_hp:
            print(f"  Patient onset: {_patient_onset_hp} ({_patient_onset_label})")
    except Exception as _ex:
        print(f"  WARN: ontology.onset_axis unavailable ({_ex}); onset columns disabled")
        _patient_onset_hp = ''
        _patient_onset_label = ''
        extract_disease_onset = lambda _x: ('', [])  # noqa: E731
        onset_match = lambda _p, _d: None  # noqa: E731
        onset_label = lambda _x: ''  # noqa: E731

    # Pathway disease concept (-opathy) layer. Maps gene → mTORopathy /
    # RASopathy / mitochondriopathy / lysosomal_storage / channelopathy /
    # DNA_repair_disorder / ciliopathy / complementopathy with state and
    # actionability. Failure is non-fatal — the columns simply stay blank.
    try:
        from ontology.pathway_concept import annotate_variant as _annotate_pathway_concept
    except Exception as _ex:
        print(f"  WARN: ontology.pathway_concept unavailable ({_ex}); pathway columns disabled")
        _annotate_pathway_concept = lambda _g: {  # noqa: E731
            'Pathway_Concept': '', 'Pathway_System': '', 'Pathway_System_Desc': '',
            'Pathway_State': '', 'Pathway_Pathway': '',
            'Pathway_Actionability': '', 'Pathway_Evidence': '',
            'Pathway_System_Auto': '', 'Pathway_System_Auto_Conf': '',
            'Pathway_System_Auto_Source': '',
        }

    from openpyxl import load_workbook, Workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.utils import get_column_letter

    print(f"Reading {args.input}...")
    wb_in = load_workbook(args.input, read_only=True)
    ws_in = wb_in['Variants']

    # Read headers
    rows = ws_in.iter_rows()
    header_row = [c.value for c in next(rows)]
    col_idx = {h: i for i, h in enumerate(header_row) if h}

    # Define clinical fields to extract
    sample = args.sample_name

    # Auto-detect sample name from column headers if needed
    # Look for xxx_DP pattern
    detected_sample = None
    for h in header_row:
        if h and str(h).endswith('_DP') and not str(h).startswith('gnomAD'):
            detected_sample = str(h).replace('_DP', '')
            break
    if detected_sample and f'{detected_sample}_DP' in col_idx:
        sample = detected_sample
        print(f"  Auto-detected sample name: {sample}")

    # ── Trio detection: resolve father/mother from PED or CLI ──────────────────
    father = (args.father_sample or '').strip()
    mother = (args.mother_sample or '').strip()
    if args.ped and os.path.isfile(args.ped):
        try:
            with open(args.ped) as _pf:
                for _ln in _pf:
                    if not _ln or _ln.startswith('#'):
                        continue
                    _parts = _ln.rstrip('\n').split('\t')
                    if len(_parts) < 6:
                        continue
                    _fid, _iid, _pat, _mat, _sex, _aff = _parts[:6]
                    if _pat != '0' and _mat != '0':
                        # Use proband row to fix sample (override auto-detect if it disagrees)
                        if f'{_iid}_DP' in col_idx:
                            if sample != _iid:
                                print(f"  PED proband {_iid} overrides auto-detected {sample}")
                                sample = _iid
                        if not father and f'{_pat}_DP' in col_idx:
                            father = _pat
                        if not mother and f'{_mat}_DP' in col_idx:
                            mother = _mat
                        break
        except Exception as _ex:
            print(f"  WARN: PED parse failed ({_ex}); continuing without trio context")

    # Drop parent assignments if the column is missing in the input Excel
    if father and f'{father}_DP' not in col_idx:
        print(f"  WARN: father {father} not in input columns; disabling Father_*")
        father = ''
    if mother and f'{mother}_DP' not in col_idx:
        print(f"  WARN: mother {mother} not in input columns; disabling Mother_*")
        mother = ''
    is_trio = bool(father or mother)
    if is_trio:
        print(f"  Trio mode: proband={sample}, father={father or '-'}, mother={mother or '-'}")

    # Find sample-specific columns
    gt_col = col_idx.get(f'{sample}_GT', col_idx.get('GT'))
    dp_col = col_idx.get(f'{sample}_DP', col_idx.get('DP'))
    ab_col = col_idx.get(f'{sample}_AB', col_idx.get('AB'))
    gq_col = col_idx.get(f'{sample}_GQ', col_idx.get('GQ'))
    print(f"  DP col: {f'{sample}_DP'} -> idx {dp_col}")
    print(f"  AB col: {f'{sample}_AB'} -> idx {ab_col}")

    # Map source columns
    field_map = {
        'Chr': 'CHROM',
        'Pos': 'POS',
        'Ref': 'REF',
        'Alt': 'ALT',
        'Gene': 'SYMBOL',
        'Consequence': 'Consequence',
        'IMPACT': 'IMPACT',
        'HGVSc': 'HGVSc',
        'HGVSp': 'HGVSp',
        'Disease': 'clinvar_trait',
        'MOI': 'MANE_SELECT',  # placeholder - will compute
        'HGMD_Class': 'HGMD_CLASS',
        'HGMD_Phen': 'HGMD_PHEN',
        'ClinVar': 'ClinVar_CLNSIG',
        'ClinVar_Review': 'clinvar_review',
        'gnomAD_AF': 'gnomAD4.1_joint_AF',
        'gnomAD_Hom': 'gnomAD4.1_joint_nhomalt',
        'gnomAD_EAS_AF': 'gnomAD4.1_joint_EAS_AF',
        'gnomAD_EAS_Hom': 'gnomAD4.1_joint_EAS_nhomalt' if 'gnomAD4.1_joint_EAS_nhomalt' in col_idx else None,
        'ToMMo_AF': 'ToMMo_AF',
        'ToMMo_Hom': 'ToMMo_nhomalt',
        'SpliceAI_max': None,  # computed
        'REVEL': 'REVEL_score',
        'CADD': 'CADD_phred',
        'AlphaMissense': 'AlphaMissense_score',
        'MetaDome': 'MetaDome',
        'PrimateAI': 'PrimateAI_score',
        'PrimateAI_pred': 'PrimateAI_pred',
        'popEVE': 'popEVE_score',
        'popEVE_pred': 'popEVE_pred',
        'pLI': 'gnomAD_pLI',
        'pRec': 'gnomAD_pRec',
        'LOEUF': 'gnomAD_LOEUF',
        'MOEUF': 'gnomAD_MOEUF',
        'Aloft_prob_Dom': 'Aloft_prob_Dominant',
        'Aloft_prob_Rec': 'Aloft_prob_Recessive',
        'MisFit_D': 'MisFit_D_pred_stringent',
        'LoF': None,  # computed from Consequence
        'Human_Pheno': 'HPO_name',
        'Mouse_Pheno': 'MGI_mouse_phenotype',
        'Mouse_Gene': 'MGI_mouse_gene',
        'Zebrafish_Pheno': 'ZFIN_zebrafish_phenotype_quality',
        'Zebrafish_Gene': 'ZFIN_zebrafish_gene',
        'DP': f'{sample}_DP',
        'AB': f'{sample}_AB',
        'GQ': f'{sample}_GQ',
        'MANE': 'MANE_SELECT',
        'Canonical': 'CANONICAL',
    }

    # SpliceAI columns
    spliceai_cols = ['SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL',
                     'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']

    # Read all data
    print("Extracting clinical fields...")
    variants = []
    for row in rows:
        vals = [c.value for c in row]
        if len(vals) < 10:
            continue

        def get(col_name):
            idx = col_idx.get(col_name)
            if idx is not None and idx < len(vals):
                return vals[idx]
            return None

        # Compute SpliceAI max
        spliceai_max = 0
        for sc in spliceai_cols:
            v = safe_float(get(sc))
            if v is not None and v > spliceai_max:
                spliceai_max = v

        # ToMMo AF
        tommo_af = safe_float(get('ToMMo_AF'))

        # Disease name priority: HGMD DM/DM? > ClinVar > OMIM > GenCC > Orphanet > HGMD other
        # Variant-specific sources first, then gene-level sources
        # Source tag: [H]=HGMD, [C]=ClinVar, [O]=OMIM, [G]=GenCC, [Orp]=Orphanet
        disease = ''
        disease_src = ''
        _generic_diseases = {'not_specified', 'not_provided', 'not specified', 'not provided',
            'Inborn genetic diseases', 'Inborn_genetic_diseases',
            'Rare genetic disease', 'Hereditary disease', 'See cases'}
        hgmd_class = safe_str(get('HGMD_CLASS'))
        hgmd_phen = fix_url_encoding(get('HGMD_PHEN'))

        def _clean_disease(raw_val, src_key):
            """Clean disease name, return (name, is_valid).

            Scans ALL delimited entries and keeps every non-generic name, joined
            with '; '. Genes can map to several diseases — dbNSFP packs multiple
            GenCC titles into one field separated by ';' (e.g. TAOK2 =
            "immunodeficiency disease;autism spectrum disorder"). Splitting on ';'
            as well as '&'/'|' stops us from silently dropping the others and
            surfacing only an arbitrary first entry. When a phenotype context is
            given, matching titles are listed first."""
            if not raw_val:
                return '', False
            s = safe_str(raw_val)
            if s in ('', '-', '.'):
                return '', False
            s = s.replace('_', ' ')
            names = []
            # Split multi-value on ';', '&' and '|' and collect meaningful entries
            for entry in s.replace('|', '&').replace(';', '&').split('&'):
                entry = entry.strip()
                if not entry:
                    continue
                if src_key == 'MIM_disease' and entry.startswith('[MIM:'):
                    entry = entry.split(']', 1)[-1].strip()
                if entry.lower() in ('not provided', 'not specified', '') or entry in _generic_diseases:
                    continue
                if entry not in names:
                    names.append(entry)
            if not names:
                return '', False
            if _phenotype_context:
                _match = [n for n in names if any(t in n.lower() for t in _phenotype_context)]
                _rest = [n for n in names if n not in _match]
                names = _match + _rest
            return '; '.join(names), True

        # HGMD_PHEN validity: VEP truncates at comma (%2C); truncated fragments
        # start with '_' (e.g. '_dilated') — skip those.
        def _hgmd_ok():
            if not hgmd_phen:
                return False
            _hp = hgmd_phen.strip()
            return bool(_hp) and not _hp.startswith('_') and not _hp.startswith(' ') and _hp[:1].isupper()

        # Two complementary disease views — keep BOTH, since neither is always
        # right: the gene-level canonical disease (GenCC/OMIM) is robust against
        # incidental variant annotations, but for a confirmed pathogenic variant
        # the variant-specific HGMD-DM / ClinVar condition can be the more precise
        # diagnosis.
        #   Disease_Gene    = GenCC > OMIM            (what the GENE is established for)
        #   Disease_Variant = HGMD-DM > ClinVar > HGMD(weak) > Orphanet (this VARIANT)
        #   Disease         = Disease_Gene if present else Disease_Variant (primary)
        disease_gene = ''
        for src, tag in [('GenCC_disease_title', '[G]'), ('MIM_disease', '[O]')]:
            name, valid = _clean_disease(get(src), src)
            if valid:
                disease_gene = f'{name} {tag}'
                break
        disease_variant = ''
        if hgmd_class == 'DM' and _hgmd_ok():
            disease_variant = f'{hgmd_phen} [H]'
        if not disease_variant:
            for src, tag in [('clinvar_trait', '[C]'), ('ClinVar_CLNDN', '[C]')]:
                name, valid = _clean_disease(get(src), src)
                if valid:
                    disease_variant = f'{name} {tag}'
                    break
        if not disease_variant and _hgmd_ok():     # HGMD DM? / non-DM (weakest)
            disease_variant = f'{hgmd_phen} [H]'
        if not disease_variant:
            name, valid = _clean_disease(get('Orphanet_disorder'), 'Orphanet_disorder')
            if valid:
                disease_variant = f'{name} [Orp]'
        disease = disease_gene or disease_variant

        # MOI: priority MOI > GenCC > infer from MIM_disease
        moi = safe_str(get('MOI'))
        if not moi:
            gencc_moi = safe_str(get('GenCC_model_of_inheritance'))
            if gencc_moi:
                # Normalize: Autosomal_dominant -> AD, Autosomal_recessive -> AR, X-linked -> XL
                gl = gencc_moi.lower().replace('_', ' ')
                if 'dominant' in gl:
                    moi = 'AD'
                elif 'recessive' in gl:
                    moi = 'AR'
                elif 'x-linked' in gl or 'x linked' in gl:
                    moi = 'XL'
                elif 'mitochondrial' in gl:
                    moi = 'MT'
                else:
                    moi = gencc_moi.replace('_', ' ')

        v = {
            'Chr': safe_str(get('CHROM')),
            'Pos': get('POS'),
            'Ref': safe_str(get('REF')),
            'Alt': safe_str(get('ALT')),
            'Gene': safe_str(get('SYMBOL')),
            'Consequence': safe_str(get('Consequence')),
            'IMPACT': safe_str(get('IMPACT')),
            'HGVSc': safe_str(get('HGVSc')),
            'HGVSp': fix_hgvsp(safe_str(get('HGVSp'))),
            'Name': hgvs_variant_name(safe_str(get('SYMBOL')), safe_str(get('HGVSc')),
                                      fix_hgvsp(safe_str(get('HGVSp'))), safe_str(get('CHROM')),
                                      get('POS'), safe_str(get('REF')), safe_str(get('ALT')),
                                      safe_str(get('MANE_SELECT')), safe_str(get('MANE'))),
            'Disease': disease,
            'Disease_Gene': disease_gene,
            'Disease_Variant': disease_variant,
            'MOI': moi,
            'HGMD_Class': safe_str(get('HGMD_CLASS')),
            'ClinVar': safe_str(get('ClinVar_CLNSIG')),
            'ClinVar_Review': safe_str(get('clinvar_review')),
            'gnomAD_AF': safe_float(get('gnomAD4.1_joint_AF')) or safe_float(get('gnomADg_AF')) or safe_float(get('gnomADe_AF')),
            'gnomAD_Hom': safe_int(get('gnomAD4.1_joint_nhomalt') or get('gnomAD2.1.1_exomes_controls_nhomalt')),
            'gnomAD_EAS_AF': safe_float(get('gnomAD4.1_joint_EAS_AF')),
            'ToMMo_AF': tommo_af,
            'ToMMo_Hom': safe_int(get('ToMMo_nhomalt')),
            'SpliceAI_max': round(spliceai_max, 3) if spliceai_max > 0 else None,
            'REVEL': safe_float(get('REVEL_score')),
            'CADD': safe_float(get('CADD_phred')),
            'AlphaMissense': safe_float(get('AlphaMissense_score')),
            'MetaDome': safe_float(get('MetaDome')),
            'PrimateAI': safe_float(get('PrimateAI_score')),
            'PrimateAI_pred': safe_str(get('PrimateAI_pred')),
            'popEVE': safe_float(get('popEVE_score')),
            'popEVE_pred': safe_str(get('popEVE_pred')),
            'popEVE_interp': popeve_interp(safe_float(get('popEVE_score'))),
            'pLI': safe_float(get('gnomAD_pLI')),
            'pRec': safe_float(get('gnomAD_pRec')),
            'LOEUF': safe_float(get('gnomAD_LOEUF')),
            'MOEUF': safe_float(get('gnomAD_MOEUF')),
            'Aloft_prob_Dom': safe_float(get('Aloft_prob_Dominant')),
            'Aloft_prob_Rec': safe_float(get('Aloft_prob_Recessive')),
            'MisFit_D': safe_str(get('MisFit_D_pred_stringent')),
            'LoF': 'Yes' if any(t in safe_str(get('Consequence') or '') for t in [
                'stop_gained', 'frameshift_variant', 'splice_donor_variant',
                'splice_acceptor_variant', 'start_lost', 'stop_lost',
                'transcript_ablation']) else None,
            'Gene_Mechanism': None,  # computed below
            'Human_Pheno': fix_url_encoding(get('HPO_name')),
            'Mouse_Pheno': fix_url_encoding(get('MGI_mouse_phenotype')),
            'Mouse_Gene': safe_str(get('MGI_mouse_gene')),
            'Zebrafish_Pheno': fix_url_encoding(get('ZFIN_zebrafish_phenotype_quality')),
            'Zebrafish_Gene': safe_str(get('ZFIN_zebrafish_gene')),
            'DP': get(f'{sample}_DP'),
            'AB': safe_float(get(f'{sample}_AB')),
            'GQ': get(f'{sample}_GQ'),
            'GT': safe_str(get(f'{sample}_GT')),
            'AB_Flag': None,  # computed below
            'Father_GT': safe_str(get(f'{father}_GT')) if father else None,
            'Father_DP': get(f'{father}_DP') if father else None,
            'Father_AB': safe_float(get(f'{father}_AB')) if father else None,
            'Father_GQ': get(f'{father}_GQ') if father else None,
            'Father_AB_Flag': None,  # computed below if father present
            'Mother_GT': safe_str(get(f'{mother}_GT')) if mother else None,
            'Mother_DP': get(f'{mother}_DP') if mother else None,
            'Mother_AB': safe_float(get(f'{mother}_AB')) if mother else None,
            'Mother_GQ': get(f'{mother}_GQ') if mother else None,
            'Mother_AB_Flag': None,  # computed below if mother present
            'Trio_Inheritance': None,  # computed below if is_trio
            'MANE': safe_str(get('MANE_SELECT')),
            'Canonical': safe_str(get('CANONICAL')),
            # Authoritative inheritance sources — kept internally for MOI_full
            # computation. Not added to out_cols since MOI_full already
            # exposes the resolved value. dbNSFP_gene exports
            # GenCC_model_of_inheritance reliably; MIM_inheritance is rarely
            # populated upstream so it is read only as a best-effort.
            'MIM_inheritance': safe_str(get('MIM_inheritance')),
            'GenCC_inheritance': safe_str(get('GenCC_model_of_inheritance')),
        }

        # ClinVar Stars (Review Status → 0-4 stars)
        _review = safe_str(v.get('ClinVar_Review') or '')
        _stars_map = {
            'practice_guideline': '★★★★',
            'reviewed_by_expert_panel': '★★★',
            'criteria_provided,_multiple_submitters,_no_conflicts': '★★',
            'criteria_provided': '★',
            'criteria_provided,_conflicting_interpretations': '★(conflicting)',
            'no_assertion_criteria_provided': '☆',
            'no_assertion_provided': '☆',
            'no_classification_provided': '☆',
            'no_classification_for_the_single_variant': '☆',
        }
        # Normalize review string for matching
        _review_norm = _review.lower().replace(' ', '_').replace(',_', ',_')
        v['ClinVar_Stars'] = None
        for _pat, _stars in _stars_map.items():
            if _pat in _review_norm or _review_norm.startswith(_pat.split(',')[0]):
                v['ClinVar_Stars'] = _stars
                break
        if not v['ClinVar_Stars'] and _review:
            if 'practice' in _review_norm:
                v['ClinVar_Stars'] = '★★★★'
            elif 'expert' in _review_norm:
                v['ClinVar_Stars'] = '★★★'
            elif 'multiple' in _review_norm and 'no_conflict' in _review_norm:
                v['ClinVar_Stars'] = '★★'
            elif 'criteria' in _review_norm:
                v['ClinVar_Stars'] = '★'
            elif 'no_assertion' in _review_norm or 'no_classif' in _review_norm:
                v['ClinVar_Stars'] = '☆'

        # Gene Mechanism: LoF / GoF / DN inference (multi-evidence)
        # Evidence sources:
        #   1. ClinGen HI Score: 3=sufficient → LoF
        #   2. gnomAD pLI + truncating → LoF
        #   3. Aloft prob_Dominant → DN/GoF, prob_Recessive → LoF
        #   4. MisFit_D = D → dominant-negative missense
        #   5. MOEUF < 0.6 + low pLI → GoF/DN pattern (missense constrained, LoF tolerated)
        #   6. LOEUF < 0.35 + truncating → LoF
        _mechanisms = []
        _hi_score = safe_str(get('ClinGen_Haploinsufficiency_Score') or '')
        _consequence = safe_str(get('Consequence') or '')
        _is_truncating = any(t in _consequence for t in [
            'stop_gained', 'frameshift_variant', 'splice_donor_variant',
            'splice_acceptor_variant', 'start_lost', 'transcript_ablation'])
        _is_missense = 'missense_variant' in _consequence
        _pli_val = safe_float(get('gnomAD_pLI'))
        _loeuf_val = safe_float(get('gnomAD_LOEUF'))
        _moeuf_val = safe_float(get('gnomAD_MOEUF'))
        _aloft_dom = safe_float(get('Aloft_prob_Dominant'))
        _aloft_rec = safe_float(get('Aloft_prob_Recessive'))
        _misfit_d = safe_str(get('MisFit_D_pred_stringent') or '')

        # Mechanism has TWO components, kept separate:
        #   Mechanism_Gene    = what the GENE's disease works through, from gene
        #                       constraint/dosage (ClinGen HI, pLI, MOEUF/LOEUF) —
        #                       independent of this particular variant.
        #   Mechanism_Variant = how THIS variant likely acts, from its consequence
        #                       (truncating→LoF) and variant predictors (MisFit,
        #                       Aloft). This is what selects the disease in
        #                       mechanism-divergent genes.
        _mech_gene, _mech_var = [], []
        # ── gene-level (constraint / dosage) ──
        if _hi_score == '3':
            _mech_gene.append('LoF/haploinsuff(HI=3)')
        elif _hi_score == '2':
            _mech_gene.append('LoF?(HI=2)')
        if _pli_val is not None and _pli_val > 0.9:
            _mech_gene.append('LoF-intolerant(pLI>0.9)')
        elif _loeuf_val is not None and _loeuf_val < 0.35:
            _mech_gene.append('LoF-intolerant(LOEUF<0.35)')
        if (_moeuf_val is not None and _moeuf_val < 0.6
                and (_pli_val is None or _pli_val < 0.5)):
            _mech_gene.append('GoF/DN-gene(missense-constrained,LoF-tolerated)')
        # ── variant-level (this variant's action) ──
        if _is_truncating:
            _mech_var.append('LoF(truncating)')
        if _misfit_d == 'D' and _is_missense:
            _mech_var.append('DN(MisFit)')
        if _aloft_dom is not None and _aloft_dom > 0.5:
            _mech_var.append('LoF-Dom(Aloft)')
        elif _aloft_rec is not None and _aloft_rec > 0.5:
            _mech_var.append('LoF-Rec(Aloft)')
        if _is_missense and any('GoF/DN' in m for m in _mech_gene) and not _mech_var:
            _mech_var.append('GoF/DN?(missense in GoF/DN gene)')

        v['Mechanism_Gene'] = '|'.join(_mech_gene) if _mech_gene else None
        v['Mechanism_Variant'] = '|'.join(_mech_var) if _mech_var else None
        # combined view (backward compatible with the old Gene_Mechanism column)
        _combined = _mech_gene + _mech_var
        v['Gene_Mechanism'] = '|'.join(_combined) if _combined else None
        # Disease note uses the VARIANT mechanism (it determines the acting mode),
        # falling back to the gene-level expectation.
        v['Mechanism_Disease_Note'] = mechanism_disease_note(
            v.get('Gene'), v['Mechanism_Variant'] or v['Mechanism_Gene'] or '')

        # Variant-level observed zygosity (complements the gene-level MOI)
        v['Zygosity'] = zygosity_from_gt(v.get('GT'), v.get('Chr'))
        # Operative inheritance × mechanism class FOR THIS VARIANT (resolves
        # dual-mode AD/AR genes via zygosity + variant mechanism + gene dosage)
        v['Inheritance_Mechanism'] = classify_inheritance_mechanism(
            v['Zygosity'], v.get('Mechanism_Variant'), v.get('Mechanism_Gene'),
            moi, _is_truncating, _is_missense)

        # ── AB quality flags (proband + parents when present) ──────────────────
        v['AB_Flag'] = _classify_ab_flag(v.get('GT'), v.get('AB'))
        if father:
            v['Father_AB_Flag'] = _classify_ab_flag(v.get('Father_GT'), v.get('Father_AB'))
        if mother:
            v['Mother_AB_Flag'] = _classify_ab_flag(v.get('Mother_GT'), v.get('Mother_AB'))

        # ── Trio segregation pattern (de novo / inherited / mendel violation) ──
        if is_trio:
            v['Trio_Inheritance'] = _classify_trio_inheritance(
                v.get('GT'), v.get('Father_GT'), v.get('Mother_GT'),
                chrom=v.get('Chr'),
            )

        variants.append(v)

    wb_in.close()
    print(f"  {len(variants)} variants extracted")

    # ToMMo 61K AF + nhomalt lookup (if not already in source Excel).
    # We back-fill BOTH ToMMo_AF and ToMMo_Hom in one bcftools query so the
    # clinical sheets show Japanese-population AF even when VEP --custom was
    # configured with the wrong path.
    need_tommo = not any(v.get('ToMMo_Hom') for v in variants[:100]) or \
                 not any(v.get('ToMMo_AF')  for v in variants[:100])
    if need_tommo:
        print("  Annotating ToMMo 61K AF + nhomalt...")
        _TOMMO61K_DIR = '/data/extradrive21/NGS/reference/JMORP'
        _TOMMO61K_PAT = 'tommo-61kjpn-20250616-GRCh38-snvindel-af-autosome-{chrom}.vcf.gz'
        _TOMMO61K_CHRX = [
            os.path.join(_TOMMO61K_DIR, 'tommo-61kjpn-20250616-GRCh38-snvindel-af-chrXY_PAR2-chrX.vcf.gz'),
            os.path.join(_TOMMO61K_DIR, 'tommo-61kjpn-20250616-GRCh38-snvindel-af-chrXY_PAR3-chrX.vcf.gz'),
        ]
        if not os.path.isdir(_TOMMO61K_DIR):
            print(f"  WARN: ToMMo dir {_TOMMO61K_DIR} not found — skipping ToMMo annotation")
        else:
            by_chrom = {}
            for v in variants:
                chrom = safe_str(v.get('Chr'))
                pos = v.get('Pos')
                if chrom and pos:
                    c = chrom if chrom.startswith('chr') else f'chr{chrom}'
                    by_chrom.setdefault(c, set()).add(f'{c}:{pos}')
            # Stores (af, nhomalt) tuples
            tommo_map = {}
            pos_tommo_map = {}  # position-only fallback (keep max nhomalt entry)
            for chrom, region_set in by_chrom.items():
                vcf_paths = []
                auto_path = os.path.join(_TOMMO61K_DIR, _TOMMO61K_PAT.format(chrom=chrom))
                if os.path.exists(auto_path):
                    vcf_paths.append(auto_path)
                if chrom == 'chrX':
                    vcf_paths.extend([p for p in _TOMMO61K_CHRX if os.path.exists(p)])
                if not vcf_paths:
                    continue
                regions_list = list(region_set)
                for vcf_path in vcf_paths:
                    for i in range(0, len(regions_list), 500):
                        batch = regions_list[i:i + 500]
                        try:
                            result = subprocess.run(
                                ['bcftools', 'query', '-f',
                                 '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\t%INFO/nhomalt\n',
                                 '-r', ','.join(batch), vcf_path],
                                capture_output=True, text=True, timeout=120)
                            for line in result.stdout.strip().split('\n'):
                                if not line:
                                    continue
                                parts = line.split('\t')
                                if len(parts) < 6:
                                    continue
                                alts = parts[3].split(',')
                                afs   = parts[4].split(',')
                                nhoms = parts[5].split(',')
                                for j, alt_val in enumerate(alts):
                                    af = afs[j] if j < len(afs) else afs[0]
                                    nh = nhoms[j] if j < len(nhoms) else nhoms[0]
                                    ref_val = parts[2]
                                    tommo_map[(parts[0], str(parts[1]), ref_val, alt_val)] = (af, nh)
                                    pk = (parts[0], str(parts[1]))
                                    try:
                                        if int(nh) > int((pos_tommo_map.get(pk) or ('0', '0'))[1]):
                                            pos_tommo_map[pk] = (af, nh)
                                    except (ValueError, TypeError):
                                        if pk not in pos_tommo_map:
                                            pos_tommo_map[pk] = (af, nh)
                                    if len(ref_val) > 1 and len(alt_val) > 1 and len(ref_val) == len(alt_val):
                                        tommo_map[(parts[0], str(parts[1]), ref_val[0], alt_val[0])] = (af, nh)
                        except Exception:
                            pass
            matched = 0
            for v in variants:
                chrom = safe_str(v.get('Chr'))
                c = chrom if chrom.startswith('chr') else f'chr{chrom}'
                pos_str = str(v.get('Pos', ''))
                ref = safe_str(v.get('Ref'))
                alt = safe_str(v.get('Alt'))
                pair = tommo_map.get((c, pos_str, ref, alt))
                if pair is None and (len(ref) > 1 or len(alt) > 1):
                    pair = pos_tommo_map.get((c, pos_str))
                if pair is not None:
                    af, nh = pair
                    if v.get('ToMMo_AF') in (None, ''):
                        v['ToMMo_AF'] = safe_float(af)
                    if v.get('ToMMo_Hom') in (None, ''):
                        v['ToMMo_Hom'] = safe_int(nh)
                    matched += 1
            print(f"  ToMMo 61K: {len(tommo_map)} map entries, {matched} variants annotated (AF+Hom)")

    # MetaDome tolerance landscape lookup (if not already in source Excel)
    need_metadome = not any(v.get('MetaDome') for v in variants[:200])
    if need_metadome:
        _METADOME_BED = '/data/extradrive21/NGS/reference/metadome/metadome_hg38.bed.gz'
        if os.path.exists(_METADOME_BED):
            print("  Annotating MetaDome tolerance...")
            by_chrom_md = {}
            for v in variants:
                chrom = safe_str(v.get('Chr'))
                pos = v.get('Pos')
                if chrom and pos:
                    c = chrom if chrom.startswith('chr') else f'chr{chrom}'
                    by_chrom_md.setdefault(c, set()).add(f'{c}:{pos}-{pos}')
            md_map = {}
            for chrom, region_set in by_chrom_md.items():
                regions_list = list(region_set)
                for i in range(0, len(regions_list), 500):
                    batch = regions_list[i:i + 500]
                    try:
                        result = subprocess.run(
                            ['tabix', _METADOME_BED] + batch,
                            capture_output=True, text=True, timeout=120)
                        for line in result.stdout.strip().split('\n'):
                            if not line:
                                continue
                            parts = line.split('\t')
                            if len(parts) >= 5:
                                # BED: chrom, start, end, name, dn_ds
                                start = int(parts[1])
                                end = int(parts[2])
                                dn_ds = parts[4]
                                for p in range(start, end + 1):
                                    pk = (parts[0], str(p))
                                    if pk not in md_map:
                                        md_map[pk] = dn_ds
                    except Exception:
                        pass
            md_matched = 0
            for v in variants:
                if v.get('MetaDome') is not None:
                    continue
                chrom = safe_str(v.get('Chr'))
                c = chrom if chrom.startswith('chr') else f'chr{chrom}'
                pos_str = str(v.get('Pos', ''))
                md = md_map.get((c, pos_str))
                if md is not None:
                    try:
                        v['MetaDome'] = round(float(md), 4)
                        md_matched += 1
                    except (ValueError, TypeError):
                        pass
            print(f"  MetaDome: {len(md_map)} positions, {md_matched} variants annotated")

    # ── Human Phenotype (HPO) full lookup from dbNSFP_gene ──
    # VEP only emits the first HPO term per variant. Load gene-level HPO list directly.
    _DBNSFP_GENE = '/data/extradrive3/reference/dbnsfp/dbNSFP5.3_gene.gz'
    if os.path.exists(_DBNSFP_GENE):
        print("  Loading HPO terms from dbNSFP_gene...")
        gene_hpo = {}
        try:
            import gzip
            with gzip.open(_DBNSFP_GENE, 'rt') as f:
                hdr_line = f.readline().rstrip('\n').split('\t')
                hpo_idx = hdr_line.index('HPO_name') if 'HPO_name' in hdr_line else None
                gene_idx = hdr_line.index('Gene_name') if 'Gene_name' in hdr_line else 0
                if hpo_idx is not None:
                    for line in f:
                        cols = line.rstrip('\n').split('\t')
                        if len(cols) <= max(hpo_idx, gene_idx):
                            continue
                        gene = cols[gene_idx]
                        hpo_str = cols[hpo_idx]
                        if gene and hpo_str and hpo_str not in ('.', ''):
                            # dbNSFP HPO_name is ';' separated. Replace with ' | ' for display.
                            terms = [t.strip() for t in hpo_str.split(';') if t.strip()]
                            if terms:
                                gene_hpo[gene] = ' | '.join(terms)
            print(f"  HPO map: {len(gene_hpo)} genes loaded")
            # Apply to variants
            hpo_matched = 0
            for v in variants:
                g = v.get('Gene', '')
                if g and g in gene_hpo:
                    v['Human_Pheno'] = gene_hpo[g]
                    hpo_matched += 1
            print(f"  HPO annotated: {hpo_matched} variants")
        except Exception as ex:
            print(f"  HPO load error: {ex}")

    # Create output workbook
    wb = Workbook()
    hfont = Font(bold=True, color='FFFFFF', size=10)
    hfill = PatternFill(start_color='1a2742', end_color='1a2742', fill_type='solid')
    thin_border = Border(
        bottom=Side(style='thin', color='E0E0E0')
    )

    # ── Annotate every variant with MOI_full + MOI_Warning ──
    # Compute once before sheet writing so all sheets see the same values.
    # MIM_inheritance / OMIM_inheritance is treated as authoritative when present
    # so HPO term aggregation does not contaminate dominant-only or recessive-
    # only genes.
    for v in variants:
        omim_i  = v.get('MIM_inheritance') or v.get('OMIM_inheritance') or ''
        gencc_i = v.get('GenCC_inheritance') or ''
        v['MOI_full'] = compute_moi_full(
            v.get('MOI'), v.get('Human_Pheno'), v.get('Disease'),
            omim_i, gencc_i, source=args.moi_source, gene=v.get('Gene') or '')
        warn_level, warn_reason = check_moi_consistency(
            v.get('MOI'), v['MOI_full'], v.get('Human_Pheno'), v.get('Disease'))
        # 最新OMIM genemap2 の疾患エントリ数を MOI / MOI_full 表示に付与
        # （例: AGRN 'AD/AR' → 'AR(1)/AD(0)' — ADはOMIM裏付けゼロと分かる）
        _g = v.get('Gene') or ''
        v['MOI_full'] = moi_with_omim_counts(v['MOI_full'], _g)
        if v.get('MOI'):
            v['MOI'] = moi_with_omim_counts(v['MOI'], _g)
        v['MOI_Warning'] = warn_level
        v['MOI_Warning_Reason'] = warn_reason

        # ── HPO Age-of-Onset axis ─────────────────────────────────────────
        # Disease onset is pulled from Human_Pheno (the gene-level HPO term
        # union); we keep the *earliest* onset term mentioned. Patient onset
        # is the same for every variant in this run (sample-level CLI arg).
        d_hp, _ = extract_disease_onset(v.get('Human_Pheno'))
        v['Patient_Onset']   = _patient_onset_label
        v['Disease_Onset']   = onset_label(d_hp)
        _om = onset_match(_patient_onset_hp, d_hp) if _patient_onset_hp and d_hp else None
        v['Onset_Match']     = '' if _om is None else round(_om, 3)

        # ── Pathway disease concept (-opathy) ─────────────────────────────
        # Gene-level annotation: which clinical pathway concept does this
        # gene belong to, what biological state is implied, and what (if
        # any) targeted therapy / surveillance applies.
        v.update(_annotate_pathway_concept(v.get('Gene')))

    # Clinical output columns. MOI_full is inserted right after MOI so the
    # raw vs expanded inheritance is visually adjacent. Onset trio sits
    # between MOI_Warning and gnomAD_AF — adjacent to the inheritance block,
    # which keeps "what disease, how inherited, when onset?" together.
    out_cols = [
        'Chr', 'Pos', 'Ref', 'Alt', 'Gene', 'Name',
        'Disease', 'Disease_Gene', 'Disease_Variant', 'Human_Pheno',
        'MOI', 'Zygosity', 'Inheritance_Mechanism', 'MOI_full', 'MOI_Warning',
        'Patient_Onset', 'Disease_Onset', 'Onset_Match',
        'Pathway_Concept', 'Pathway_System', 'Pathway_System_Desc',
        'Pathway_System_Auto', 'Pathway_System_Auto_Conf',
        'Pathway_State', 'Pathway_Actionability', 'Pathway_Evidence',
        'gnomAD_AF', 'gnomAD_Hom', 'ToMMo_AF', 'ToMMo_Hom', 'gnomAD_EAS_AF',
        'HGMD_Class', 'ClinVar', 'ClinVar_Review', 'ClinVar_Stars',
        'SpliceAI_max', 'REVEL', 'CADD', 'AlphaMissense', 'PrimateAI', 'popEVE', 'popEVE_pred', 'popEVE_interp', 'MetaDome',
        'Consequence', 'IMPACT', 'HGVSc', 'HGVSp',
        'pLI', 'pRec', 'LOEUF', 'MOEUF', 'LoF',
        'Mechanism_Gene', 'Mechanism_Variant', 'Gene_Mechanism', 'Mechanism_Disease_Note',
        'Aloft_prob_Dom', 'Aloft_prob_Rec', 'MisFit_D',
        'Mouse_Pheno', 'Mouse_Gene', 'Zebrafish_Pheno', 'Zebrafish_Gene',
        'GT', 'DP', 'AB', 'GQ', 'AB_Flag',
    ]
    if is_trio:
        out_cols += [
            'Father_GT', 'Father_DP', 'Father_AB', 'Father_GQ', 'Father_AB_Flag',
            'Mother_GT', 'Mother_DP', 'Mother_AB', 'Mother_GQ', 'Mother_AB_Flag',
            'Trio_Inheritance',
        ]
    out_cols += ['MANE', 'Canonical']

    def write_sheet(ws, data, title=None):
        # Header
        for j, col in enumerate(out_cols, 1):
            c = ws.cell(row=1, column=j, value=col)
            c.font = hfont
            c.fill = hfill
            c.alignment = Alignment(horizontal='center')

        # Data
        for i, v in enumerate(data, 2):
            for j, col in enumerate(out_cols, 1):
                val = v.get(col)
                c = ws.cell(row=i, column=j, value=val)
                c.border = thin_border
                # Color coding
                if col == 'ClinVar':
                    s = safe_str(val).lower()
                    if 'pathogenic' in s and 'benign' not in s:
                        c.font = Font(color='CC0000', bold=True)
                elif col == 'HGMD_Class' and safe_str(val) == 'DM':
                    c.font = Font(color='CC0000', bold=True)
                elif col == 'IMPACT' and safe_str(val) == 'HIGH':
                    c.font = Font(color='CC0000', bold=True)
                elif col == 'gnomAD_AF':
                    af = safe_float(val)
                    if af is not None and af < 0.001:
                        c.font = Font(color='006600')
                elif col == 'MOI_Warning':
                    sv = safe_str(val)
                    if sv == 'WARN':
                        c.fill = PatternFill(start_color='F5B041', end_color='F5B041', fill_type='solid')
                        c.font = Font(color='FFFFFF', bold=True)
                    elif sv == 'MISSING':
                        c.fill = PatternFill(start_color='FCF3CF', end_color='FCF3CF', fill_type='solid')
                    elif sv == 'HPO_only':
                        c.fill = PatternFill(start_color='F9E79F', end_color='F9E79F', fill_type='solid')
                        c.font = Font(color='7D6608', italic=True)
                    elif sv == 'INFO':
                        c.fill = PatternFill(start_color='D6EAF8', end_color='D6EAF8', fill_type='solid')
                elif col == 'MOI_full':
                    raw = safe_str(v.get('MOI'))
                    full = safe_str(val)
                    if full and raw and raw not in full:
                        c.fill = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
                        c.font = Font(color='B9770E', bold=True)
                    elif full and '/' in full:
                        c.fill = PatternFill(start_color='FEF5E7', end_color='FEF5E7', fill_type='solid')
                elif col == 'Onset_Match':
                    om = safe_float(val)
                    if om is not None:
                        if om >= 0.875:
                            # Strong onset concordance — green
                            c.fill = PatternFill(start_color='D5F5E3', end_color='D5F5E3', fill_type='solid')
                            c.font = Font(color='196F3D', bold=True)
                        elif om <= 0.25:
                            # Onset mismatch — red, this disease is unlikely given patient age
                            c.fill = PatternFill(start_color='FADBD8', end_color='FADBD8', fill_type='solid')
                            c.font = Font(color='922B21', bold=True)
                elif col == 'Pathway_Concept' and val:
                    # Bold purple — concept membership is rare and clinically
                    # meaningful. Multi-concept genes (POLG = mito + DNA repair)
                    # appear pipe-joined.
                    c.fill = PatternFill(start_color='E8DAEF', end_color='E8DAEF', fill_type='solid')
                    c.font = Font(color='5B2C6F', bold=True)
                elif col == 'Pathway_System' and val:
                    # Which cellular system is broken (病態軸). Teal-tinted so it
                    # reads as the parent grouping above the purple -opathy concept.
                    c.fill = PatternFill(start_color='D1F2EB', end_color='D1F2EB', fill_type='solid')
                    c.font = Font(color='117864', bold=True)
                elif col == 'Pathway_System_Desc' and val:
                    c.alignment = Alignment(wrap_text=True, vertical='top')
                    c.font = Font(color='0E6655')
                elif col == 'Pathway_System_Auto' and val:
                    # GO-derived guess (no curated concept). Grey italic so it
                    # reads as provisional, distinct from the teal curated axis.
                    c.font = Font(color='7B7D7D', italic=True)
                elif col == 'Pathway_System_Auto_Conf' and val:
                    sv = safe_str(val)
                    if sv == 'high':
                        c.font = Font(color='117864')
                    elif sv == 'low':
                        c.font = Font(color='B03A2E', italic=True)
                    else:
                        c.font = Font(color='7B7D7D', italic=True)
                elif col == 'Pathway_Evidence':
                    sv = safe_str(val)
                    if 'strong' in sv:
                        c.font = Font(color='196F3D', bold=True)
                    elif 'emerging' in sv:
                        c.font = Font(color='B9770E', bold=True)
                    elif 'limited' in sv:
                        c.font = Font(color='7B7D7D', italic=True)

        # Auto-width based on content
        for j, col in enumerate(out_cols, 1):
            max_len = len(col)
            # Sample first 100 data rows for width
            for row_idx in range(2, min(len(data) + 2, 102)):
                cell = ws.cell(row=row_idx, column=j)
                if cell.value is not None:
                    max_len = max(max_len, len(str(cell.value)))
            ws.column_dimensions[get_column_letter(j)].width = min(max_len + 2, 50)

        # Freeze header
        ws.freeze_panes = 'A2'

    # Sheet 1: All Variants (sorted by IMPACT, then gnomAD_AF)
    impact_order = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}
    all_sorted = sorted(variants, key=lambda x: (
        impact_order.get(x.get('IMPACT', ''), 4),
        x.get('gnomAD_AF') if x.get('gnomAD_AF') is not None else 999,
    ))
    ws_all = wb.active
    ws_all.title = 'All Variants'
    write_sheet(ws_all, all_sorted)

    # Sheet 2: ClinVar P/LP
    clinvar_plp = [v for v in variants
                   if any(k in safe_str(v.get('ClinVar', '')).lower()
                         for k in ['pathogenic', 'likely_pathogenic'])]
    clinvar_plp.sort(key=lambda x: safe_str(x.get('ClinVar', '')))
    ws_cv = wb.create_sheet('ClinVar P_LP')
    write_sheet(ws_cv, clinvar_plp)

    # Sheet 3: HGMD DM
    hgmd_dm = [v for v in variants if safe_str(v.get('HGMD_Class', '')) in ('DM', 'DM?')]
    hgmd_dm.sort(key=lambda x: safe_str(x.get('HGMD_Class', '')))
    ws_hg = wb.create_sheet('HGMD DM')
    write_sheet(ws_hg, hgmd_dm)

    # Sheet 4: SpliceAI >= 0.5
    spliceai = [v for v in variants if (v.get('SpliceAI_max') or 0) >= 0.5]
    spliceai.sort(key=lambda x: -(x.get('SpliceAI_max') or 0))
    ws_sp = wb.create_sheet('SpliceAI>=0.5')
    write_sheet(ws_sp, spliceai)

    # Sheet 5: REVEL >= 0.5
    revel = [v for v in variants if (v.get('REVEL') or 0) >= 0.5]
    revel.sort(key=lambda x: -(x.get('REVEL') or 0))
    ws_re = wb.create_sheet('REVEL>=0.5')
    write_sheet(ws_re, revel)

    # Sheet 6: CADD >= 25
    cadd25 = [v for v in variants if (v.get('CADD') or 0) >= 25]
    cadd25.sort(key=lambda x: -(x.get('CADD') or 0))
    ws_ca25 = wb.create_sheet('CADD>=25')
    write_sheet(ws_ca25, cadd25)

    # Sheet 7: CADD >= 20
    cadd20 = [v for v in variants if (v.get('CADD') or 0) >= 20]
    cadd20.sort(key=lambda x: -(x.get('CADD') or 0))
    ws_ca20 = wb.create_sheet('CADD>=20')
    write_sheet(ws_ca20, cadd20)

    # Sheet 8: AlphaMissense >= 0.564
    am = [v for v in variants if (v.get('AlphaMissense') or 0) >= 0.564]
    am.sort(key=lambda x: -(x.get('AlphaMissense') or 0))
    ws_am = wb.create_sheet('AlphaMissense Pathogenic')
    write_sheet(ws_am, am)

    # Sheet 9: popEVE Pathogenic
    # NB dbNSFP popEVE_pred is unpopulated here; popEVE_score is a log-ratio where
    # MORE NEGATIVE = more pathogenic (range ~[-6,0]). Filtering on the (empty)
    # _pred string always yielded 0; use the score (<= -1.0) instead.
    # popEVE_score <= -4.0 is a strongly-deleterious cutoff. Applied over ALL
    # variants (like the other score sheets here), a looser cutoff floods the
    # sheet (>>2000 rows → dropped by the report's size cap); -4.0 yields a
    # focused, clinically-reviewable list of the strongest popEVE predictions.
    def _is_popeve_path(v):
        s = v.get('popEVE')
        if s is not None and s != 0 and s <= -4.0:
            return True
        return bool(v.get('popEVE_pred')) and 'pathogenic' in str(v.get('popEVE_pred', '')).lower()
    popeve = [v for v in variants if _is_popeve_path(v)]
    popeve.sort(key=lambda x: (x.get('popEVE') if x.get('popEVE') is not None else 0))  # most negative (pathogenic) first
    ws_pe = wb.create_sheet('popEVE Pathogenic')
    write_sheet(ws_pe, popeve)

    # Sheet: MOI_Inconsistency
    #   raw MOI と HPO/Disease タグから導出した MOI_full が不整合の variant を分離
    #   WARN     → 矛盾あり (raw cite mode not supported by HPO/Disease)
    #   MISSING  → raw + curated + HPO すべて空 (or 空だったが今は HPO_only に救済)
    #   HPO_only → curated/raw/tag 空、HPO のみから MOI_full を得た低信頼ケース
    #   INFO は除外 (dual-mode geneの単一形式表記は正常範囲)
    _warn_order = {'WARN': 0, 'MISSING': 1, 'HPO_only': 2}
    moi_warn = [v for v in variants if v.get('MOI_Warning') in _warn_order]
    moi_warn.sort(key=lambda x: (
        _warn_order.get(x.get('MOI_Warning'), 9),
        safe_str(x.get('Gene', '')),
    ))
    if moi_warn:
        ws_moi = wb.create_sheet('MOI_Inconsistency')
        # Lead with the warning columns for fast triage, then the canonical clinical layout
        moi_cols = (['MOI_Warning', 'MOI_Warning_Reason', 'Gene',
                     'Disease_Gene', 'Disease_Variant', 'MOI', 'Zygosity', 'Inheritance_Mechanism', 'MOI_full',
                     'Human_Pheno', 'ClinVar', 'HGMD_Class', 'Chr', 'Pos', 'Ref', 'Alt',
                     'IMPACT', 'Consequence', 'HGVSc', 'HGVSp'])
        for j, col in enumerate(moi_cols, 1):
            c = ws_moi.cell(row=1, column=j, value=col)
            c.font = hfont; c.fill = hfill; c.alignment = Alignment(horizontal='center')
        for i, v in enumerate(moi_warn, 2):
            for j, col in enumerate(moi_cols, 1):
                cell = ws_moi.cell(row=i, column=j, value=v.get(col))
                cell.border = thin_border
                if col == 'MOI_Warning':
                    sv = safe_str(cell.value)
                    if sv == 'WARN':
                        cell.fill = PatternFill(start_color='F5B041', end_color='F5B041', fill_type='solid')
                        cell.font = Font(color='FFFFFF', bold=True)
                    elif sv == 'MISSING':
                        cell.fill = PatternFill(start_color='FCF3CF', end_color='FCF3CF', fill_type='solid')
                    elif sv == 'HPO_only':
                        cell.fill = PatternFill(start_color='F9E79F', end_color='F9E79F', fill_type='solid')
                        cell.font = Font(color='7D6608', italic=True)
        ws_moi.freeze_panes = 'A2'
        ws_moi.column_dimensions['B'].width = 60

    # Sheet: ARCOMP (AR compound het candidates: AR gene with 2+ different variants)
    ar_by_gene = {}
    for v in variants:
        moi = str(v.get('MOI', '') or '')
        if 'AR' not in moi:
            continue
        gene = str(v.get('Gene', '') or '')
        if not gene:
            continue
        key = (str(v.get('Chr','')), str(v.get('Pos','')), str(v.get('Ref','')), str(v.get('Alt','')))
        ar_by_gene.setdefault(gene, {})[key] = v

    arcomp_variants = []
    for gene, var_dict in sorted(ar_by_gene.items()):
        if len(var_dict) >= 2:
            for v in var_dict.values():
                arcomp_variants.append(v)

    if arcomp_variants:
        ws_arcomp = wb.create_sheet('ARCOMP')
        write_sheet(ws_arcomp, arcomp_variants)

    arcomp_genes = sum(1 for g, vd in ar_by_gene.items() if len(vd) >= 2)
    print(f"  ARCOMP:           {len(arcomp_variants)} variants in {arcomp_genes} genes")

    # Sheet: Column Definitions (定義)
    ws_def = wb.create_sheet('Column Definitions')
    definitions = [
        ('Column', 'Source', 'Description (EN)', '説明 (JP)'),
        ('Chr', 'VEP CHROM', 'Chromosome', '染色体'),
        ('Pos', 'VEP POS', 'Genomic position (GRCh38)', 'ゲノム座標 (GRCh38)'),
        ('Ref', 'VEP REF', 'Reference allele', 'リファレンスアレル'),
        ('Alt', 'VEP ALT', 'Alternative allele', 'オルタナティブアレル'),
        ('Gene', 'VEP SYMBOL', 'Gene symbol (HGNC)', '遺伝子シンボル (HGNC)'),
        ('Disease', 'Disease_Gene else Disease_Variant', 'Primary disease = gene-level (Disease_Gene) when available, else variant-level (Disease_Variant). See those two columns for both views.', '主疾患名 = 遺伝子レベル(Disease_Gene)優先、無ければ変異レベル(Disease_Variant)。両視点は各列を参照'),
        ('Disease_Gene', 'GenCC > OMIM (gene-level)', 'Disease the GENE is established for (GenCC title > OMIM). Robust against incidental variant annotations.', '遺伝子レベルの確立疾患 (GenCC > OMIM)。付随注釈に影響されない'),
        ('Disease_Variant', 'HGMD-DM > ClinVar > HGMD(weak) > Orphanet', 'Disease reported for THIS VARIANT (HGMD-DM phenotype > ClinVar condition). More precise for confirmed pathogenic variants, but can be incidental.', 'この変異に報告された疾患 (HGMD-DM > ClinVar)。確定病的変異では精密だが付随的なこともある'),
        ('Mechanism_Disease_Note', 'MECHANISM_DIVERGENT_GENES + Gene_Mechanism', 'For genes whose disease depends on GoF/LoF/DN: maps the inferred mechanism to the mechanism-appropriate disease (review prompt, not a definitive call).', '機構(GoF/LoF/DN)で疾患が分岐する遺伝子: 推論機構→機構適合疾患のレビュー注記'),
        ('Inheritance_Mechanism', 'Zygosity × Mechanism_Variant × Mechanism_Gene × MOI', 'Operative inheritance×mechanism class for THIS variant: GoF/DN→AD; LoF+haploinsufficient(het)→AD-LoF; LoF+LoF-tolerant(biallelic)→AR-LoF; LoF+het(AR gene)→AR carrier. Resolves dual-mode AD/AR genes.', 'この変異の作動 遺伝形式×機構: GoF/DN→AD; LoF+ハプロ不全(het)→AD-LoF; LoF+両アレル→AR-LoF; LoF+het(AR遺伝子)→ARキャリア。AD/AR両用遺伝子を変異ごとに判別'),
        ('Human_Pheno', 'dbNSFP HPO_name', 'Human Phenotype Ontology terms associated with the gene', 'HPO (ヒト表現型オントロジー) 用語'),
        ('MOI', 'MOI / GenCC_model_of_inheritance', 'Mode of inheritance (raw): AD, AR, XL, MT (priority: VEP MOI > GenCC)', '遺伝形式 (生): AD=常染色体優性, AR=常染色体劣性, XL=X連鎖, MT=ミトコンドリア'),
        ('MOI_full', 'Computed: raw MOI ∪ HPO terms ∪ Disease tags', 'Expanded MOI by combining raw MOI with HPO inheritance terms in Human_Pheno and [dominant?]/[recessive?] Disease tags. AD/AR for dual-mode genes.', 'MOI拡張版: 生MOI＋HPO遺伝形式＋Disease タグから合成。デュアルモード遺伝子はAD/AR表記'),
        ('MOI_Warning', 'Consistency check', 'WARN=raw MOI not supported by HPO/Disease, MISSING=raw empty AND no usable evidence, HPO_only=MOI_full derived from HPO terms only (no OMIM/GenCC/tag; low-confidence), INFO=raw is single mode of dual-mode gene (expected), empty=consistent', '整合性: WARN=生MOIがHPO/Diseaseと矛盾, MISSING=生MOI空かつ参照源なし, HPO_only=OMIM/GenCC/タグなしでHPOのみから推定(低信頼), INFO=デュアルモード遺伝子の単一形式表記(正常), 空=整合'),
        ('Patient_Onset', '--patient-onset CLI / samplesheet', 'Patient age of onset normalised onto the HPO Age-of-Onset axis (HP:0003674). Buckets: Congenital / Neonatal / Infantile / Childhood / Juvenile / Adult / Late.', '患者の発症時期 (HPO Age-of-Onset HP:0003674 軸): Congenital(出生時)/Neonatal(<28d)/Infantile(<1y)/Childhood(<5y)/Juvenile(<16y)/Adult(>=16y)/Late(>=60y) のいずれか'),
        ('Disease_Onset', 'Human_Pheno scan', 'Earliest onset HPO term mentioned in Human_Pheno for this gene (canonical onset terms only, e.g. "Neonatal onset"; "Neonatal hypotonia" is *not* matched).', '疾患既知の発症時期: Human_Pheno のHPOから抽出 (canonical onset termのみ採用)'),
        ('Onset_Match', 'Computed', 'Score in [0,1] = 1 - |patient_ord - disease_ord| / 8. 1.0 = exact bucket; 0 = max distance. Empty if either side missing. Coloring: >=0.875 green (strong), <=0.25 red (mismatch).', 'Onset一致度 [0,1]: 1.0=同一バケット, 0=最大乖離. 0.875以上=緑(強一致), 0.25以下=赤(乖離)'),
        ('Pathway_Concept', 'Curated -opathy gene lists (41 concepts)', 'Clinical pathway disease concept ("-opathy") the gene belongs to — e.g. mTORopathy / RASopathy / ciliopathy / tubulinopathy / chromatinopathy / spliceosomopathy / ribosomopathy / telomeropathy / collagenopathy / fibrillinopathy / linkeropathy / dystroglycanopathy / glycosylation_CDG / channelopathy / sarcomeropathy / laminopathy / mitochondriopathy / lysosomal_storage_disease / peroxisomopathy / interferonopathy / inflammasomopathy / complementopathy / STATopathy. Multi-concept genes (e.g. POLG = mito + DNA repair) are pipe-joined.', '臨床的pathway disease concept (-opathy 分類, 全41概念): 該当遺伝子が属する pathway disease 概念. 複数該当 (POLG=ミトコンドリア+DNA修復) はパイプ区切り'),
        ('Pathway_System', 'Concept→system axis (病態軸)', 'Which cellular SYSTEM is broken — the axis above the -opathy concept: 発生シグナル系 / 細胞のアンテナ・骨格系 / 遺伝子発現装置系 / 結合組織・細胞外基質系 / 興奮性・収縮系 / 細胞小器官・代謝・分解系 / 免疫・炎症系. Groups many -opathy concepts by the cell machine that fails. Pipe-joined when a gene spans two systems.', 'どの細胞システムが壊れているか (病態軸): -opathy 概念の一段上の分類。発生シグナル系/細胞のアンテナ・骨格系/遺伝子発現装置系/結合組織・細胞外基質系/興奮性・収縮系/細胞小器官・代謝・分解系/免疫・炎症系。複数システムに跨る場合はパイプ区切り'),
        ('Pathway_System_Desc', 'Concept→system axis (病態軸)', 'One-paragraph explanation of WHAT machine fails and HOW the symptoms then fall out of it (e.g. "膜の電気的興奮性と筋収縮の装置が壊れる軸。ミオトニア・周期性麻痺・心筋症・不整脈として表れる"). The narrative companion to Pathway_System. Joined by " || " across systems.', 'どの細胞装置が壊れ、その結果どんな症状の出方になるかの説明文 (Pathway_System の解説版). 複数システムは " || " 区切り'),
        ('Pathway_System_Auto', 'GO auto-classification (dbNSFP GO + MitoCarta)', 'AUTO (provisional) system axis inferred from the gene\'s Gene-Ontology terms, populated ONLY when the gene has no curated -opathy concept. Covers ~12,000 extra genes the curated layer does not reach. NEVER treat as authoritative — it is a GO keyword guess, flagged with confidence. Curated Pathway_System always takes precedence.', '自動推定の病態軸 (dbNSFP の GO 注釈 + MitoCarta から機械分類). curated 概念が無い遺伝子のみ埋まる (約12000遺伝子を追加カバー). あくまで暫定の参考値で、curated Pathway_System が優先。信頼度フラグ付き'),
        ('Pathway_System_Auto_Conf', 'GO auto-classification', 'Confidence of the auto axis: high (specific localization e.g. cilium/sarcomere, or MitoCarta) / medium (process term) / low (broad term). Lower confidence = look before trusting.', '自動推定の信頼度: high (繊毛/サルコメア等の特異的局在 or MitoCarta) / medium (過程GO) / low (広いGO). low ほど要確認'),
        ('Pathway_State', 'Concept-derived', 'Typical molecular state when this concept is affected: hyperactivation / loss of function / substrate accumulation / gain or loss of function / repair deficiency / structural disruption / dysregulated activation.', 'pathway 異常時の典型的な分子状態 (hyperactivation, loss of function, accumulation, ...)'),
        ('Pathway_Actionability', 'Concept-derived', 'Known targeted therapy or surveillance for this pathway concept. Multiple recommendations are joined by " || ". Example: rapamycin/everolimus for mTORopathy, MEK inhibitors for RASopathy, ERT for lysosomal storage, eculizumab for complementopathy.', '当該pathway conceptに対する既知の標的治療・監視. 複数推奨は " || " 区切り (例: mTORopathy→rapamycin, RASopathy→MEK阻害, lysosomal→ERT, complementopathy→eculizumab)'),
        ('Pathway_Evidence', 'Concept-derived', 'Evidence level for the actionability: strong / emerging / limited / supportive_only.', 'actionability の根拠レベル: strong (確立) / emerging (臨床試験段階) / limited (限定的) / supportive_only (対症療法のみ)'),
        ('gnomAD_AF', 'VEP gnomAD4.1_joint_AF', 'gnomAD v4.1 global allele frequency', 'gnomAD v4.1 全体アレル頻度'),
        ('gnomAD_Hom', 'VEP gnomAD4.1_joint_nhomalt', 'gnomAD v4.1 homozygous individual count', 'gnomAD v4.1 ホモ接合体数'),
        ('ToMMo_AF', 'VEP ToMMo_AF', 'ToMMo 61KJPN allele frequency (Japanese population)', 'ToMMo 61K日本人アレル頻度'),
        ('ToMMo_Hom', 'ToMMo 61K nhomalt', 'ToMMo 61KJPN homozygous count (real data from per-chrom VCFs)', 'ToMMo 61Kホモ接合体数（実データ）'),
        ('gnomAD_EAS_AF', 'VEP gnomAD4.1_joint_EAS_AF', 'gnomAD v4.1 East Asian allele frequency', 'gnomAD v4.1 東アジア人アレル頻度'),
        ('SpliceAI_max', 'VEP SpliceAI_pred_DS_*', 'Maximum SpliceAI delta score (AG/AL/DG/DL)', 'SpliceAIスプライシング予測スコアの最大値'),
        ('REVEL', 'VEP REVEL_score', 'REVEL missense pathogenicity score (0-1)', 'REVELミスセンス病原性スコア'),
        ('CADD', 'VEP CADD_phred', 'CADD phred-scaled pathogenicity score', 'CADD phredスケール病原性スコア'),
        ('AlphaMissense', 'VEP AlphaMissense_score', 'AlphaMissense pathogenicity score (>=0.564 = pathogenic)', 'AlphaMissenseスコア (>=0.564=病原性)'),
        ('MetaDome', 'VEP MetaDome (custom BED)', 'MetaDome tolerance landscape dN/dS score (<0.7=intolerant, >1.3=tolerant)', 'MetaDome耐性スコア (<0.7=不耐性, >1.3=耐性)'),
        ('Consequence', 'VEP Consequence', 'Variant consequence (SO terms)', 'バリアントの結果 (SO用語)'),
        ('IMPACT', 'VEP IMPACT', 'Impact severity: HIGH/MODERATE/LOW/MODIFIER', '影響の重大度'),
        ('HGVSc', 'VEP HGVSc', 'HGVS coding DNA notation', 'HGVS コーディングDNA表記'),
        ('HGVSp', 'VEP HGVSp', 'HGVS protein notation', 'HGVS タンパク質表記'),
        ('HGMD_Class', 'HGMD CLASS', 'HGMD classification: DM (disease-causing), DM? (probable), DP, DFP, FP', 'HGMD分類: DM=疾患原因, DM?=疑い, DP=多型, DFP=機能多型, FP=機能多型'),
        ('ClinVar', 'VEP ClinVar_CLNSIG', 'ClinVar clinical significance', 'ClinVar臨床的意義'),
        ('ClinVar_Review', 'VEP clinvar_review', 'ClinVar review status (star rating)', 'ClinVarレビューステータス'),
        ('Mouse_Pheno', 'dbNSFP MGI_mouse_phenotype', 'Mouse phenotype from MGI database', 'MGIマウス表現型'),
        ('Mouse_Gene', 'dbNSFP MGI_mouse_gene', 'Mouse ortholog gene symbol', 'MGIマウスオーソログ遺伝子'),
        ('Zebrafish_Pheno', 'dbNSFP ZFIN_zebrafish_phenotype_quality', 'Zebrafish phenotype from ZFIN', 'ZFINゼブラフィッシュ表現型'),
        ('Zebrafish_Gene', 'dbNSFP ZFIN_zebrafish_gene', 'Zebrafish ortholog gene symbol', 'ZFINゼブラフィッシュオーソログ遺伝子'),
        ('DP', 'Sample {sample}_DP', 'Read depth at variant position', 'バリアント位置のリード深度'),
        ('AB', 'Sample {sample}_AB', 'Allele balance (alt reads / total reads)', 'アレルバランス'),
        ('GQ', 'Sample {sample}_GQ', 'Genotype quality (Phred-scaled)', 'ジェノタイプ品質'),
        ('MANE', 'VEP MANE_SELECT', 'MANE Select transcript ID', 'MANE Select転写産物ID'),
        ('Canonical', 'VEP CANONICAL', 'Whether this is the canonical transcript (YES/NO)', 'カノニカル転写産物かどうか'),
    ]
    for i, row_data in enumerate(definitions, 1):
        for j, val in enumerate(row_data, 1):
            cell = ws_def.cell(row=i, column=j, value=val)
            if i == 1:
                cell.font = hfont
                cell.fill = hfill
                cell.alignment = Alignment(horizontal='center')
            else:
                cell.border = thin_border
    ws_def.column_dimensions['A'].width = 18
    ws_def.column_dimensions['B'].width = 30
    ws_def.column_dimensions['C'].width = 60
    ws_def.column_dimensions['D'].width = 40
    ws_def.freeze_panes = 'A2'

    # Save
    wb.save(args.output)

    print(f"\nClinical Fields Excel: {args.output}")
    print(f"  All Variants:     {len(all_sorted)}")
    print(f"  ClinVar P/LP:     {len(clinvar_plp)}")
    print(f"  HGMD DM:          {len(hgmd_dm)}")
    print(f"  SpliceAI >= 0.5:  {len(spliceai)}")
    print(f"  REVEL >= 0.5:     {len(revel)}")
    print(f"  CADD >= 25:       {len(cadd25)}")
    print(f"  CADD >= 20:       {len(cadd20)}")
    print(f"  AlphaMissense:    {len(am)}")
    print(f"  popEVE Pathogenic:{len(popeve)}")
    _moi_warn_n = sum(1 for v in variants if v.get('MOI_Warning') == 'WARN')
    _moi_miss_n = sum(1 for v in variants if v.get('MOI_Warning') == 'MISSING')
    _moi_hpo_n  = sum(1 for v in variants if v.get('MOI_Warning') == 'HPO_only')
    _moi_info_n = sum(1 for v in variants if v.get('MOI_Warning') == 'INFO')
    print(f"  MOI consistency:  WARN={_moi_warn_n} MISSING={_moi_miss_n} HPO_only={_moi_hpo_n} INFO={_moi_info_n} (dual-mode)")


if __name__ == '__main__':
    main()
