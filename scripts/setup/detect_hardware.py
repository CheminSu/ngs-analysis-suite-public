#!/usr/bin/env python3
"""detect_hardware.py — ホスト資源を検出して Nextflow の conf/hardware.config を生成。

「GitHubからDLしたパイプラインを、各自のハード（CPU/メモリ/GPU）に合わせて一度設定
すればどこでも動く」ための事前設定。CPU/メモリ上限と GPU 有無(Parabricks可否)を検出し、
`conf/hardware.config` へ書き出す。nextflow.config はこのファイルが存在すれば自動 include
して、自動検出既定値を上書きする。

使い方:
    python3 scripts/setup/detect_hardware.py                # nextflow/conf/hardware.config に書出し
    python3 scripts/setup/detect_hardware.py --print        # 生成せず検出結果のみ表示
    python3 scripts/setup/detect_hardware.py --cpus 8 --mem-gb 32 --out /path/conf/hardware.config
    python3 scripts/setup/detect_hardware.py --reserve-cpus 2 --mem-headroom 0.1

GUI からは detect() を呼び、write_config() で保存できる（PyQt/Tkinter どちらからでも）。
"""
import os, sys, shutil, subprocess, argparse, json


def _total_cpus():
    try:
        return os.cpu_count() or 1
    except Exception:
        return 1


def _total_mem_gb():
    # /proc/meminfo (Linux) 優先、無ければ os.sysconf、最後に psutil
    try:
        with open('/proc/meminfo') as fh:
            for line in fh:
                if line.startswith('MemTotal'):
                    kb = int(''.join(c for c in line if c.isdigit()))
                    return kb / 1024 / 1024
    except Exception:
        pass
    try:
        return (os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES')) / (1024 ** 3)
    except Exception:
        return 16.0


def _detect_gpu():
    """(has_gpu, [names], total_vram_gb) を返す。nvidia-smi 依存。"""
    if not shutil.which('nvidia-smi'):
        return False, [], 0
    try:
        out = subprocess.run(
            ['nvidia-smi', '--query-gpu=name,memory.total', '--format=csv,noheader,nounits'],
            capture_output=True, text=True, timeout=15)
        names, vram = [], 0
        for line in out.stdout.strip().splitlines():
            if ',' in line:
                name, mem = line.split(',', 1)
                names.append(name.strip())
                try:
                    vram += int(mem.strip()) / 1024  # MiB→GiB
                except ValueError:
                    pass
        return (len(names) > 0), names, round(vram, 1)
    except Exception:
        return False, [], 0


def detect(reserve_cpus=2, mem_headroom=0.1):
    total_cpus = _total_cpus()
    total_mem = _total_mem_gb()
    has_gpu, gpu_names, vram = _detect_gpu()
    max_cpus = max(1, total_cpus - reserve_cpus)
    max_mem_gb = max(4, int(total_mem * (1.0 - mem_headroom)))
    # Parabricks(GPU) は概ね 16GB+ VRAM を要する。満たさなければ CPU フォールバック推奨。
    parabricks_ok = has_gpu and vram >= 16
    return {
        'total_cpus': total_cpus, 'max_cpus': max_cpus,
        'total_mem_gb': round(total_mem, 1), 'max_memory': f'{max_mem_gb}.GB',
        'has_gpu': has_gpu, 'gpu_names': gpu_names, 'vram_gb': vram,
        'use_gpu_gatk_recommended': parabricks_ok,
        'recommended_profiles': (['gpu'] if parabricks_ok else []),
    }


def render_config(info, max_time='72.h'):
    gpu_note = (f"検出GPU: {', '.join(info['gpu_names'])} (VRAM {info['vram_gb']} GB)"
                if info['has_gpu'] else "GPU未検出 → CPUフォールバック (use_gpu_gatk=false)")
    profiles_hint = ("  -profile gpu を併用可" if info['use_gpu_gatk_recommended']
                     else "  GPUなし: -profile を付けず GATK(CPU) で実行")
    return f"""/*
 * conf/hardware.config — detect_hardware.py が自動生成 (git管理外)。
 * ホスト: {info['total_cpus']} cores / {info['total_mem_gb']} GB RAM
 * {gpu_note}
 *
 * nextflow.config がこのファイルの存在を検出して自動 include し、
 * 自動検出既定の max_cpus / max_memory を本値で上書きする。
 *{profiles_hint}
 */

params {{
    max_cpus            = {info['max_cpus']}
    max_memory          = '{info['max_memory']}'
    max_time            = '{max_time}'
    // GPU (Parabricks) 可否。false なら GATK(CPU) HaplotypeCaller にフォールバック。
    use_gpu_gatk        = {str(info['use_gpu_gatk_recommended']).lower()}
}}

executor {{
    // 同時実行タスク数の目安 (コア数に比例、上限16)。
    queueSize = {min(16, max(2, info['max_cpus'] // 2))}
}}
"""


def write_config(info, out_path, max_time='72.h'):
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, 'w') as fh:
        fh.write(render_config(info, max_time))
    return out_path


def _default_out():
    # scripts/setup/detect_hardware.py → ../../nextflow/conf/hardware.config
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.normpath(os.path.join(here, '..', '..', 'nextflow', 'conf', 'hardware.config'))


def main():
    ap = argparse.ArgumentParser(description='ホスト資源を検出し conf/hardware.config を生成')
    ap.add_argument('--out', default=_default_out(), help='出力先 (既定: nextflow/conf/hardware.config)')
    ap.add_argument('--cpus', type=int, help='max_cpus を手動指定 (検出値を上書き)')
    ap.add_argument('--mem-gb', type=int, help='max_memory(GB) を手動指定')
    ap.add_argument('--reserve-cpus', type=int, default=2, help='OS用に確保するコア数 (既定2)')
    ap.add_argument('--mem-headroom', type=float, default=0.1, help='メモリのヘッドルーム割合 (既定0.1)')
    ap.add_argument('--max-time', default='72.h', help='max_time (既定72.h)')
    ap.add_argument('--print', action='store_true', dest='print_only', help='生成せず検出結果のみ表示')
    ap.add_argument('--json', action='store_true', help='検出結果をJSONで表示')
    args = ap.parse_args()

    info = detect(reserve_cpus=args.reserve_cpus, mem_headroom=args.mem_headroom)
    if args.cpus:
        info['max_cpus'] = args.cpus
    if args.mem_gb:
        info['max_memory'] = f'{args.mem_gb}.GB'

    if args.json:
        print(json.dumps(info, ensure_ascii=False, indent=2)); return
    print("=== ホスト資源検出 ===")
    print(f"  CPU: {info['total_cpus']} cores → max_cpus={info['max_cpus']}")
    print(f"  RAM: {info['total_mem_gb']} GB → max_memory={info['max_memory']}")
    if info['has_gpu']:
        print(f"  GPU: {', '.join(info['gpu_names'])} (VRAM {info['vram_gb']} GB) "
              f"→ Parabricks {'可 (use_gpu_gatk=true, -profile gpu)' if info['use_gpu_gatk_recommended'] else '不可(VRAM<16GB): CPUフォールバック'}")
    else:
        print("  GPU: 未検出 → CPUフォールバック (use_gpu_gatk=false)")
    if args.print_only:
        print("\n--- 生成される conf/hardware.config (プレビュー) ---")
        print(render_config(info, args.max_time)); return
    path = write_config(info, args.out, args.max_time)
    print(f"\n書出し: {path}")
    print("→ 以後 nextflow.config が自動 include。GPU利用時は `-profile gpu` を併用。")


if __name__ == '__main__':
    main()
