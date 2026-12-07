#!/usr/bin/env python3
"""compare_offpeak.py — OFF-PEAK (on+off-target, LOO-PCA) の出力を現行 standalone CNV (cnv_segments.tsv) と
イベント単位で突き合わせる (ガイド §13/§14-E)。truth set が無いので「一致集計」のみ (感度/PPV は出さない)。

  compare_offpeak.py --offpeak-calls <method_eval/offpeak/calls> --samples samples.tsv --cohort-root <B> --out <dir>
     [--min-ro 0.5] [--segments-rel reanalysis/cnv_bml_v2/cnv_wes_out/cnv_segments.tsv]

OFF-PEAK HQ = |Z-score_cor|>5 & Ploidy!=2 & PQ>2 & CQ>2.5 & QUAL>3 (03_OFF-PEAK.R の CNVs-all.HQ.tsv と同じ定義)。targets-only ファイルは列名が Ploidy-qual/CNV-qual。
出力: per_sample.tsv (件数と一致数)、standalone_vs_offpeak.tsv (現行 High/ReviewRequired 各コールの OFF-PEAK 側一致)、
      offpeak_only.tsv (OFF-PEAK HQ で現行に無いもの; ClinVar-patho / 稀 (Nb_overlapping_samples<=1) / サイズ付き)、
      offpeak_hq_calls.bed (BED4, harness.py --call offpeak=... 用)"""
import argparse, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from harness import ro, size_class  # noqa

HQ = dict(PQ=2, CQ=2.5, QUAL=3, Z=5)   # 03_OFF-PEAK.R: |Z-score_cor|>5 & Ploidy!=2 & PQ>2 & CQ>2.5 & QUAL>3


def load_offpeak(calls_dir, sid, targets_only=False):
    f = os.path.join(calls_dir, sid, f'{sid}-merged{"_targets-only" if targets_only else ""}.tsv')
    if not os.path.exists(f):
        return None
    d = pd.read_csv(f, sep='\t', low_memory=False)
    d = d.rename(columns={'Ploidy-qual': 'PQ', 'CNV-qual': 'CQ'})
    d['cnv_type'] = d.Type.map({'deletion': 'DEL', 'duplication': 'DUP'}).fillna(d.Type.str.upper())
    d['hq'] = (d['Z-score_cor'].abs() > HQ['Z']) & (d.Ploidy.astype(str) != '2') & (d.PQ > HQ['PQ']) & (d.CQ > HQ['CQ']) & (d.QUAL > HQ['QUAL'])
    d['on_target'] = d.Genes.astype(str) != '-'
    d['size'] = d.End - d.Begin
    d = d.rename(columns={'gnomAD-CNV_1%': 'gnomad_1pct', 'ClinVar-patho_included': 'clinvar_patho_included'})
    return d


def overlap_frac(a, b):
    """a に対する b の被覆率 (a の何割が b に含まれるか)"""
    ov = min(a[2], b[2]) - max(a[1], b[1])
    return 0.0 if a[0] != b[0] or ov <= 0 else ov / (a[2] - a[1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--offpeak-calls', required=True); ap.add_argument('--samples', required=True)
    ap.add_argument('--cohort-root', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--min-ro', type=float, default=0.5)
    ap.add_argument('--segments-rel', default='reanalysis/cnv_bml_v2/cnv_wes_out/cnv_segments.tsv')
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    S = pd.read_csv(a.samples, sep='\t')
    per, sv, oo, bed = [], [], [], []
    for r in S.itertuples():
        seg_f = os.path.join(a.cohort_root, r.sample_dir, a.segments_rel)
        op = load_offpeak(a.offpeak_calls, r.sid); opt = load_offpeak(a.offpeak_calls, r.sid, targets_only=True)
        if op is None or not os.path.exists(seg_f):
            per.append(dict(sid=r.sid, status='MISSING')); continue
        seg = pd.read_csv(seg_f, sep='\t', low_memory=False)
        seg = seg[seg.confidence.isin(['High', 'ReviewRequired']) & seg.cnv_type.isin(['DEL', 'DUP'])]
        st = [(x.chrom, int(x.start), int(x.end), x.cnv_type, x) for x in seg.itertuples()]
        hq = op[op.hq]; hq_t = opt[opt.hq]
        ov = [(x.Chromosome, int(x.Begin), int(x.End), x.cnv_type, x) for x in hq.itertuples()]
        ovt = [(x.Chromosome, int(x.Begin), int(x.End), x.cnv_type, x) for x in hq_t.itertuples()]
        allc = [(x.Chromosome, int(x.Begin), int(x.End), x.cnv_type, x) for x in op.itertuples()]   # 低品質も含む
        for c in ov:
            bed.append((r.sid, c[0], c[1], c[2], c[3]))
        # 現行コール → OFF-PEAK
        n_ro = n_any = n_lq = 0
        for s in st:
            m_ro = [c for c in ov if c[3] == s[3] and ro(s[:4], c[:4]) >= a.min_ro]
            m_any = [c for c in ov if c[3] == s[3] and overlap_frac(s[:4], c[:4]) >= 0.5]
            m_lq = [c for c in allc if c[3] == s[3] and overlap_frac(s[:4], c[:4]) >= 0.5]
            n_ro += bool(m_ro); n_any += bool(m_any); n_lq += bool(m_lq)
            best = (m_ro or m_any or m_lq or [None])[0]
            x = s[4]
            sv.append(dict(sid=r.sid, chrom=s[0], start=s[1], end=s[2], size=size_class(s[2] - s[1]), cnv_type=s[3], confidence=x.confidence,
                           n_targets=x.n_targets, genes=str(x.gene_list)[:60], acmg=x.acmg_cnv_class, baf_supports=x.baf_supports_cnv,
                           offpeak=('HQ_RO' if m_ro else 'HQ_OVERLAP' if m_any else 'LQ_ONLY' if m_lq else 'NONE'),
                           op_begin=best[1] if best else '', op_end=best[2] if best else '', op_qual=best[4].QUAL if best else '',
                           op_PQ=best[4].PQ if best else '', op_CQ=best[4].CQ if best else '', op_nsamples=best[4].Nb_overlapping_samples if best else ''))
        # OFF-PEAK HQ → 現行 (High/ReviewRequired だけでなく全 segments とも比較)
        segall = pd.read_csv(seg_f, sep='\t', low_memory=False)
        segall = segall[segall.cnv_type.isin(['DEL', 'DUP'])]
        sa = [(x.chrom, int(x.start), int(x.end), x.cnv_type, x.confidence) for x in segall.itertuples()]
        n_hit = 0
        for c in ov:
            m = [s for s in st if s[3] == c[3] and (ro(c[:4], s[:4]) >= a.min_ro or overlap_frac(s[:4], c[:4]) >= 0.5)]
            if m:
                n_hit += 1; continue
            m2 = [s for s in sa if s[3] == c[3] and overlap_frac(c[:4], s[:4]) >= 0.3]
            x = c[4]
            oo.append(dict(sid=r.sid, chrom=c[0], start=c[1], end=c[2], size=c[2] - c[1], size_class=size_class(c[2] - c[1]), cnv_type=c[3],
                           n_targets=x.Nb_targets, on_target=x.on_target, genes=str(x.Genes)[:60], ratio=x.Ratio, QUAL=x.QUAL, PQ=x.PQ, CQ=x.CQ,
                           n_overlap_samples=x.Nb_overlapping_samples, gnomad_1pct=x.gnomad_1pct, clinvar_patho=str(x.clinvar_patho_included)[:60],
                           standalone_any_conf=';'.join(sorted({s[4] for s in m2})) or 'none'))
        per.append(dict(sid=r.sid, status='OK', standalone_HR=len(st), sa_matched_HQ_RO=n_ro, sa_matched_HQ_overlap=n_any, sa_matched_anyQ=n_lq,
                        offpeak_all=len(op), offpeak_HQ=len(ov), offpeak_HQ_ontarget=int(hq.on_target.sum()), offpeak_HQ_targetsonly_file=len(ovt),
                        offpeak_HQ_matched=n_hit, offpeak_HQ_only=len(ov) - n_hit,
                        offpeak_HQ_only_rare=sum(1 for c in ov if c[4].Nb_overlapping_samples <= 1) - sum(1 for c in ov if c[4].Nb_overlapping_samples <= 1 and any(s[3] == c[3] and (ro(c[:4], s[:4]) >= a.min_ro or overlap_frac(s[:4], c[:4]) >= 0.5) for s in st)),
                        offpeak_HQ_clinvar=int((hq.clinvar_patho_included.astype(str) != '-').sum())))
    P = pd.DataFrame(per); P.to_csv(os.path.join(a.out, 'per_sample.tsv'), sep='\t', index=False)
    pd.DataFrame(sv).to_csv(os.path.join(a.out, 'standalone_vs_offpeak.tsv'), sep='\t', index=False)
    O = pd.DataFrame(oo); O.to_csv(os.path.join(a.out, 'offpeak_only.tsv'), sep='\t', index=False)
    pd.DataFrame(bed, columns=['sid', 'chrom', 'start', 'end', 'cnv_type']).to_csv(os.path.join(a.out, 'offpeak_hq_calls.bed'), sep='\t', index=False, header=False)
    print(P.to_string(index=False))
    if sv:
        V = pd.DataFrame(sv); print('\n[現行 High/ReviewRequired → OFF-PEAK]'); print(V.groupby(['confidence', 'offpeak']).size().unstack(fill_value=0))
        print(V.groupby(['size', 'offpeak']).size().unstack(fill_value=0))
    if len(O):
        print('\n[OFF-PEAK HQ のみ] 件数', len(O), ' 稀(<=1検体)', int((O.n_overlap_samples <= 1).sum()), ' ClinVar-patho 含有', int((O.clinvar_patho != '-').sum()))
        print(O.groupby(['size_class', 'on_target']).size().unstack(fill_value=0))


if __name__ == '__main__':
    main()
