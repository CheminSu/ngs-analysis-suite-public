"""run_method.py の status.json / calls.bed 正規化 / not_run 理由記録 (2026-09-06)。
099 で 8 法すべてが無言で not run になった再発防止: 走らなかった理由が必ずファイルに残ること。"""
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import run_method as R  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_not_run_records_reason_and_dry_run_is_zero():
    R.LAST_REASON = ''
    assert R.not_run('x が無い') == 2
    assert R.LAST_REASON == 'x が無い'
    assert R.not_run('y', dry=True) == 0


def test_write_status_creates_json(tmp_path):
    R.write_status(str(tmp_path), 'foo', 'not_run', '理由')
    d = json.load(open(tmp_path / 'foo' / 'status.json'))
    assert d['status'] == 'not_run' and d['reason'] == '理由' and d['n_calls'] is None


def test_normalize_offpeak_hq_filter(tmp_path):
    d = tmp_path / 'offpeak' / 'calls' / 'S1'; d.mkdir(parents=True)
    hdr = 'ID\tChromosome\tBegin\tEnd\tType\tPloidy\tNb_targets\tZ-score_cor\tPQ\tCQ\tQUAL\n'
    rows = [('a', '16', 1000000, 1070000, 'deletion', 1, 46, -12.0, 5, 5, 9),     # HQ
            ('b', 'chr1', 100, 200, 'duplication', 3, 1, 5.5, 2.5, 2.6, 3.5),      # HQ (境界すれすれ)
            ('c', 'chr2', 100, 200, 'duplication', 3, 1, 4.9, 5, 5, 9),            # |Z| <= 5 → 除外
            ('d', 'chr3', 100, 200, 'deletion', 2, 1, 9, 5, 5, 9)]                 # Ploidy 2 → 除外
    (d / 'S1-merged.tsv').write_text(hdr + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
    out = R.normalize_calls('offpeak', str(tmp_path), 'S1')
    lines = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert [(l[0], l[3]) for l in lines] == [('chr1', 'DUP'), ('chr16', 'DEL')]
    assert lines[1][1:3] == ['1000000', '1070000'] and lines[1][6] == '46'


def test_normalize_ecole_keep_only(tmp_path):
    d = tmp_path / 'ecole'; d.mkdir()
    (d / 'ecole_calls.tsv').write_text('sample_id\tchrom\tstart\tend\tcnv_type\tverdict\tprob\n'
                                       'S1\tchr5\t10\t20\tDEL\tkeep\t0.9\nS1\tchr5\t30\t40\tDUP\treject\t0.2\n')
    out = R.normalize_calls('ecole', str(tmp_path), 'S1')
    assert open(out).read().strip().split('\t')[:4] == ['chr5', '10', '20', 'DEL']


def test_normalize_missing_returns_none(tmp_path):
    assert R.normalize_calls('offpeak', str(tmp_path), 'S1') is None
    assert R.normalize_calls('unknown_method', str(tmp_path), 'S1') is None


def test_cli_not_run_writes_status_json(tmp_path):
    """savvycnv / cnn_att は入力に依らず not_run/not_installed → status.json が必ず出る (exit 2)。"""
    for m in ('savvycnv', 'cnn_att'):
        p = subprocess.run([sys.executable, os.path.join(HERE, 'run_method.py'), 'run', '--method', m, '--sample', 'T',
                            '--bam', '/dev/null', '--fasta', '/dev/null', '--target-bed', '/dev/null', '--outdir', str(tmp_path)],
                           capture_output=True, text=True)
        assert p.returncode == 2, p.stdout + p.stderr
        st = json.load(open(tmp_path / m / 'status.json'))
        assert st['status'] in ('not_run', 'not_installed') and st['reason']


def test_offpeak_precheck_controls(tmp_path):
    """対照 BAM が 5 本未満なら mosdepth を走らせずに not_run (099 の再発防止)。"""
    class A:  # noqa
        outdir = str(tmp_path); target_bed = __file__; fasta = '/dev/null'; bam = '/dev/null'; sample = 'T'; controls = ''
    R.LAST_REASON = ''
    m = {'tool_dir': str(tmp_path)}
    (tmp_path / 'data').mkdir()
    import hashlib
    name = 'nb_' + hashlib.md5(open(__file__, 'rb').read()).hexdigest()[:10]
    (tmp_path / 'data' / f'{name}.bed').write_text('x\n' * 2000)   # 01 済み扱い (1,000 行以上で完成とみなす)
    assert R.run_offpeak(A(), m, dry=False) == 2
    assert '対照 BAM が 0 本' in R.LAST_REASON


def test_cli_makes_paths_absolute_and_realpath(tmp_path, monkeypatch):
    """Nextflow の staging symlink / 相対 outdir でも、アダプタには絶対 realpath が渡る (OFF-PEAK / docker の再発防止)。"""
    real = tmp_path / 'real'; real.mkdir(); (real / 'x.bam').write_bytes(b'')
    link_dir = tmp_path / 'work'; link_dir.mkdir(); os.symlink(real / 'x.bam', link_dir / 'x.bam')
    ctl = tmp_path / 'ctl.tsv'; ctl.write_text(f'{link_dir}/x.bam\tC1\n')
    seen = {}
    monkeypatch.setattr(R, 'ADAPTERS', {'savvycnv': lambda a, m, dry: seen.update(bam=a.bam, out=a.outdir, ctl=open(a.controls).read()) or 2})
    monkeypatch.setattr(sys, 'argv', ['run_method.py', 'run', '--method', 'savvycnv', '--sample', 'T', '--bam', str(link_dir / 'x.bam'),
                                      '--fasta', '/dev/null', '--target-bed', '/dev/null', '--controls', str(ctl), '--outdir', 'rel_out'])
    monkeypatch.chdir(tmp_path)
    try:
        R.main()
    except SystemExit as e:
        assert e.code == 2
    assert seen['bam'] == str(real / 'x.bam') and os.path.isabs(seen['out']) and seen['out'].endswith('rel_out')
    assert seen['ctl'].startswith(str(real / 'x.bam'))


def test_remove_dangling_symlinks(tmp_path):
    (tmp_path / 'ok.txt').write_text('x')
    os.symlink(tmp_path / 'ok.txt', tmp_path / 'good.lnk')
    os.symlink(tmp_path / 'nope.vcf.gz', tmp_path / 'bad.lnk')
    assert R.remove_dangling_symlinks(str(tmp_path)) == 1
    assert os.path.islink(tmp_path / 'good.lnk') and not os.path.lexists(tmp_path / 'bad.lnk')


def test_ml_exoncnv_requires_control_vcfs(tmp_path, monkeypatch):
    """対照 VCF が無ければ control-build を走らせず not_run (099: 22 分走って失敗し壊れた library と dangling link を残した)。"""
    ctl = tmp_path / 'ctl.tsv'; ctl.write_text('/dev/null\tC1\n/dev/null\tC2\n')
    monkeypatch.setattr(R, 'TOOLS', str(tmp_path / 'tools'))
    monkeypatch.setattr(R, 'sh', lambda *a, **k: (_ for _ in ()).throw(AssertionError('docker must not run')))
    class A:  # noqa
        outdir = str(tmp_path / 'out'); bam = '/dev/null'; fasta = '/dev/null'; vcf = __file__; sample = 'T'; sex = 'male'
        controls = str(ctl); control_id = 'kitX'; control_build = False; control_vcf_pattern = ''; control_sex = ''; threads = 1
    R.LAST_REASON = ''
    assert R.run_ml_exoncnv(A(), {}, dry=False) == 2
    assert 'SNV VCF が無い' in R.LAST_REASON and 'C1' in R.LAST_REASON
    assert not os.path.exists(tmp_path / 'tools' / 'ML-ExonCNV' / 'controls' / 'kitX' / '.control_build_ok')


def test_offpeak_rebuilds_truncated_processed_bed(tmp_path, monkeypatch):
    """0 バイト / 数行だけの加工済み BED は「未加工」とみなして 01 を再実行する (099: 中断の残骸で mosdepth が空走)。"""
    import hashlib
    bed = tmp_path / 'targets.bed'; bed.write_text('chr1\t100\t200\n')
    name = 'nb_' + hashlib.md5(bed.read_bytes()).hexdigest()[:10]
    (tmp_path / 'data').mkdir(); processed = tmp_path / 'data' / f'{name}.bed'; processed.write_text('')
    ctl = tmp_path / 'ctl.tsv'; ctl.write_text(''.join(f'/dev/null\tC{i}\n' for i in range(6)))
    calls = []
    def fake_sh(cmd, dry, cwd=None, env=None):
        calls.append(cmd)
        if '01_targets-processing' in cmd:
            processed.write_text('x\n' * 2000)
        return 0
    monkeypatch.setattr(R, 'sh', fake_sh)
    class A:  # noqa
        outdir = str(tmp_path / 'out'); target_bed = str(bed); fasta = '/dev/null'; bam = '/dev/null'; sample = 'T'; controls = str(ctl)
    R.LAST_REASON = ''
    rc = R.run_offpeak(A(), {'tool_dir': str(tmp_path)}, dry=False)
    assert any('01_targets-processing' in c for c in calls)
    assert rc == 2 and 'coverage-count の出力が空' in R.LAST_REASON   # 02 は fake で何も書かない → 空を検出して not_run


def test_normalize_savvycnv(tmp_path):
    d = tmp_path / 'savvycnv'; d.mkdir()
    (d / 'cnvs.tsv').write_text('chr16\t2000000\t2200000\tDeletion\t5\t1\t12.3\t12.3\t0.52\t/x/S1.coverageBinner\n'   # ヘッダ無し (実際の出力)
                                'chr9\t1\t400000\tDeletion\t5\t2\t50\t25\t0.5\t/x/PANEL1.coverageBinner\n'
                                'chr1\t1000000\t3000000\tDuplication\t9\t10\t30\t3\t1.48\t/x/S1.coverageBinner\n'
                                'chr2\t1\t1000\tOther\t1\t1\t1\t1\t1\t/x/S1.coverageBinner\n')
    out = R.normalize_calls('savvycnv', str(tmp_path), 'S1')
    rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert [(r[0], r[3], r[5]) for r in rows] == [('chr1', 'DUP', '30'), ('chr16', 'DEL', '12.3')]


def test_normalize_decont_cnrnn_espresso(tmp_path):
    d = tmp_path / 'decont'; d.mkdir()
    (d / 'DECoNT_XHMM_polished_cnvs.txt').write_text('Sample Name\tChromosome\tCNV Start Index\tCNV End Index\tXHMM Prediction\tDECoNT Polished Prediction\n'
                                                     'S1\tchr16\t1010379\t1070000\tDEL\tDEL\nS1\tchr10\t1\t900\tDUP\tNO-CALL\nOTHER\tchr1\t1\t9000\tDEL\tDEL\n')
    out = R.normalize_calls('decont', str(tmp_path), 'S1'); rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert len(rows) == 1 and rows[0][:4] == ['chr16', '1010379', '1070000', 'DEL']
    d = tmp_path / 'cnrnn' / 'predictions'; d.mkdir(parents=True)
    (d / 'Final_CNV_Predictions.csv').write_text('sample_idx,chrom,start,end,length_kb,num_markers,type,matrix_col_idx,sample_id,pred_prob,final_label,prediction_status\n'
                                                 '0,16,1010379,1070000,60.5,46,del,0,S1,0.93,1,rnn\n0,1,100,9000,8.9,3,dup,0,S1,0.2,0,rnn\n0,2,1,5000000,5000,300,dup,0,S1,,,auto-accept\n')
    out = R.normalize_calls('cnrnn', str(tmp_path), 'S1'); rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert [(r[0], r[3]) for r in rows] == [('chr16', 'DEL'), ('chr2', 'DUP')]
    d = tmp_path / 'cnv_espresso'; d.mkdir()
    (d / 'predictions.csv').write_text('SAMPLE,CHR,PRED_START,PRED_END,TYPE,Prob_DEL,Prob_Artifacts,Prob_DUP,Prob,Prediction\n'
                                       'S1,16,1010379,1070000,DEL,0.9,0.05,0.05,0.9,DEL\nS1,3,1,9000,DUP,0.1,0.8,0.1,0.8,Artifact\n')
    out = R.normalize_calls('cnv_espresso', str(tmp_path), 'S1'); rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert len(rows) == 1 and rows[0][3] == 'DEL' and rows[0][5] == '0.9'


def test_offpeak_x_prefixed_sample_dir_and_reuse(tmp_path):
    """R の make.names で '099' の出力 dir は X099 になる; 前回出力の再利用は最終ファイルがあるときだけ。"""
    d = tmp_path / 'pub' / 'calls' / 'X099'; d.mkdir(parents=True)
    (d / 'X099-merged.tsv').write_text('ID\tChromosome\tBegin\tEnd\tType\tPloidy\tNb_targets\tZ-score_cor\tPQ\tCQ\tQUAL\n'
                                       'a\t16\t1000000\t1070000\tdeletion\t1\t46\t-12\t5\t5\t9\n')
    assert R._offpeak_merged(str(tmp_path / 'pub'), '099').endswith('X099-merged.tsv')
    out = tmp_path / 'work'; out.mkdir()
    assert R.try_reuse('offpeak', str(out), '099', str(tmp_path / 'pub')) is True
    calls = R.normalize_calls('offpeak', str(out), '099')
    assert calls and open(calls).read().startswith('chr16\t1000000\t1070000\tDEL\t099')
    assert R.try_reuse('decont', str(out), '099', str(tmp_path / 'pub')) is False   # 最終出力が無い → 再実行


def test_normalize_ml_exoncnv_merges_exons(tmp_path):
    d = tmp_path / 'ml_exoncnv' / 'S1' / 'ExonResultV3'; d.mkdir(parents=True)
    (d / 'format_gene_info.txt').write_text('## version 0.5.4\n## wkcode S1\n'
        '#chr\tstart\tend\tgene_name\tgene_info_str\tbest_exon_str\tfreq\tall_freq\tinfos\tS1_exon\tS1_tag\tS1_result\n'
        'chr16\t2050000\t2050200\tTSC2\tx\tNA\t0.0\t0.0\t{}\t0/1\tloss1\treliable\n'
        'chr16\t2060000\t2060200\tTSC2\tx\tNA\t0.0\t0.0\t{}\t0/1\tloss1\trelatively_reliable\n'
        'chr16\t2070000\t2070200\tTSC2\tx\tNA\t0.0\t0.0\t{}\t0/1\tloss1\tunreliable\n'
        'chr1\t945056\t945146\tNOC2L\tx\tNA\t0.46\t0.69\t{}\t0/1\tloss2\trelatively_reliable\n'
        'chr2\t100\t200\tG2\tx\tNA\t0.0\t0.0\t{}\t0/1\tnormal\treliable\n')
    out = R.normalize_calls('ml_exoncnv', str(tmp_path), 'S1')
    rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert rows == [['chr16', '2050000', '2060200', 'DEL', 'S1', 'reliable', 'TSC2']]   # unreliable と all_freq≥0.5 と normal は除外、連続エクソンは併合


def test_standalone_to_xcnv(tmp_path):
    seg = tmp_path / 'seg.tsv'
    seg.write_text('sample_id\tchrom\tstart\tend\tcnv_type\tconfidence\tn_targets\tsignificance\tmedian_log2_ratio\n'
                   '099\tchr16\t1000000\t1070000\tDEL\tHigh\t46\t36.6\t-0.99\n099\tchr1\t1\t9000\tDUP\tLowConfidence\t2\t4\t0.3\nX\tchr2\t1\t9000\tDEL\tHigh\t5\t9\t-1\n')
    out = tmp_path / 'x.tsv'
    assert R.standalone_to_xcnv(str(seg), '099', str(out)) == 1
    rows = [l.split('\t') for l in out.read_text().strip().split('\n')]
    assert rows[0][:3] == ['SAMPLE', 'CNV', 'INTERVAL'] and rows[1][:3] == ['099', 'DEL', 'chr16:1000000-1070000'] and rows[1][8] == '99'


def test_espresso_numeric_sample_name(tmp_path):
    """数字だけの検体名 (099) は pandas で int 化されるため S099 に変換し、CNV 表の SAMPLE 列も書き換える (2026-09-07)。"""
    assert R.espresso_sample_name('099') == 'S099'
    assert R.espresso_sample_name('CTRL_S1') == 'CTRL_S1'
    src = tmp_path / 'x.tsv'
    src.write_text('SAMPLE\tCNV\tINTERVAL\n099\tDEL\tchr1:1-2\nother\tDUP\tchr2:1-2\n')
    out = R.rewrite_xcnv_sample(str(src), '099', 'S099', str(tmp_path / 'y.tsv'))
    rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert rows[1][0] == 'S099' and rows[2][0] == 'other' and rows[0][0] == 'SAMPLE'
    # normalize_calls は S099 の行を元の検体 099 として拾う
    d = tmp_path / 'cnv_espresso'; d.mkdir()
    (d / 'predictions.csv').write_text('SAMPLE,CNV,INTERVAL,Prediction,Prob\nS099,DEL,chr1:100-200,DEL,0.9\n')
    outb = R.normalize_calls('cnv_espresso', str(tmp_path), '099')
    assert outb and open(outb).read().strip() != ''


def test_same_individual_by_name():
    """099 は Twist PoN の PON_099 (同じライブラリ) と一致させる; 家系ルート規則も維持 (2026-09-07)。"""
    assert R.same_individual_by_name('099', 'PON_099')
    assert R.same_individual_by_name('PON_099', '099')
    assert not R.same_individual_by_name('099', 'PON_012')
    assert not R.same_individual_by_name('099', 'CTRL_S1')
    assert R.same_individual_by_name('FAM01', 'FAM01Fa')
    assert R.same_individual_by_name('FAM06C', 'FAM06Mo')
    assert not R.same_individual_by_name('FAM02Fa', 'FAM04U')


def test_filter_controls_and_hash(tmp_path, monkeypatch):
    rows = [['/x/PON_099.bam', 'PON_099'], ['/x/PON_012.bam', 'PON_012'], ['/x/CTRL_S1.bam', 'CTRL_S1']]
    monkeypatch.setattr(R, 'same_library', lambda a, b, region='': b.endswith('CTRL_S1.bam'))
    monkeypatch.setattr(R.os.path, 'exists', lambda p: True)
    kept, excl = R.filter_controls(rows, '/x/099.bam', '099', '')
    assert [r[1] for r in kept] == ['PON_012']
    assert dict(excl)['PON_099'].startswith('name') and dict(excl)['CTRL_S1'].startswith('same library')
    c = tmp_path / 'c.tsv'; c.write_text('/x/a.bam\tA\n/x/b.bam\tB\n')
    h1 = R.controls_hash(str(c)); c.write_text('/x/b.bam\tB\n/x/a.bam\tA\n')
    assert R.controls_hash(str(c)) == h1   # 順序に依存しない
    c.write_text('/x/a.bam\tA\n'); assert R.controls_hash(str(c)) != h1


def test_espresso_keeps_only_type_consistent(tmp_path):
    """CNV-Espresso: 入力 DEL に対する Rare_dup 予測は確認失敗として捨てる (2026-09-07)。"""
    d = tmp_path / 'cnv_espresso'; d.mkdir()
    (d / 'predictions.csv').write_text('SAMPLE,CNV,INTERVAL,Prediction,Prob\n'
                                       'S1,DEL,chr1:100-200,Rare_del,0.9\nS1,DEL,chr2:100-200,Rare_dup,0.8\nS1,DUP,chr3:100-200,Rare_dup,0.7\nS1,DEL,chr4:100-200,Artifact,0.6\n')
    out = R.normalize_calls('cnv_espresso', str(tmp_path), 'S1')
    rows = [l.split('\t') for l in open(out).read().strip().split('\n')]
    assert [(r[0], r[3]) for r in rows] == [('chr1', 'DEL'), ('chr3', 'DUP')]


def test_sambamba_depth_retry_and_skip(tmp_path, monkeypatch):
    """一過性の失敗は再試行し、既存の非空出力は再計算しない (2026-09-07)。"""
    calls = []
    def fake_sh(cmd, dry, **kw):
        calls.append(cmd); tmp = cmd.split('> ')[-1]
        if len(calls) == 1:
            return 1   # 1 回目は失敗
        open(tmp, 'w').write('x' * 2000); return 0
    monkeypatch.setattr(R, 'sh', fake_sh)
    monkeypatch.setattr(R.time if hasattr(R, 'time') else __import__('time'), 'sleep', lambda s: None)
    out = tmp_path / 'S1.read_depths.txt'
    assert R.sambamba_depth('samb', '/x/S1.bam', str(out), 4, False) == 0
    assert len(calls) == 2 and out.exists() and out.stat().st_size == 2000
    assert R.sambamba_depth('samb', '/x/S1.bam', str(out), 4, False) == 0 and len(calls) == 2   # 既存出力はスキップ


def test_evict_page_cache(tmp_path):
    f = tmp_path / 'x.bam'; f.write_bytes(b'0' * 4096); (tmp_path / 'x.bam.bai').write_bytes(b'1')
    assert R.evict_page_cache(str(f)) is True
    assert R.evict_page_cache(str(tmp_path / 'missing.bam')) is False


def test_ecole_reuse_requires_same_model(tmp_path):
    """ECOLE の前回出力はモデルが同じときだけ再利用 (2026-09-07)。"""
    import argparse
    d = tmp_path / 'ecole'; d.mkdir(); (d / 'ecole_calls.tsv').write_text('sample_id\tchrom\tstart\tend\tcnv_type\tverdict\tprob\n')
    m1 = tmp_path / 'm1.pt'; m1.write_bytes(b'x'); m2 = tmp_path / 'm2.pt'; m2.write_bytes(b'y')
    (d / 'ecole_model.txt').write_text(str(m1.resolve()) + '\n')
    a = argparse.Namespace(ecole_model=str(m2), controls='', polish_source='standalone')
    assert R.try_reuse('ecole', str(tmp_path / 'out'), 'S1', str(d), a) is False
    a.ecole_model = str(m1)
    assert R.try_reuse('ecole', str(tmp_path / 'out'), 'S1', str(d), a) is True


def test_decont_name_and_normalize(tmp_path):
    """'_' を含む検体名は DECoNT 内で分割されるため '-' に置換; 正規化では元の名前として拾う (2026-09-07)。"""
    assert R.decont_name('SMPL13_6') == 'SMPL13-6' and R.decont_name('099') == '099'
    d = tmp_path / 'decont'; d.mkdir()
    (d / 'DECoNT_XHMM_polished_cnvs.txt').write_text('Sample Name\tChromosome\tCNV Start Index\tCNV End Index\tXHMM Prediction\tDECoNT Polished Prediction\nSMPL13-6\tchr1\t100\t200\tDEL\tDEL\n')
    out = R.normalize_calls('decont', str(tmp_path), 'SMPL13_6')
    assert out and open(out).read().split('\t')[4] == 'SMPL13_6'
