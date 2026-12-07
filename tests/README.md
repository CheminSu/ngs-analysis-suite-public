# tests/

| Location | What it checks | Needs |
|---|---|---|
| `tests/test_repository_hygiene.py` | No genomic data / reports / credentials / real server addresses / personal mount paths are committed; release files exist | Python, pytest |
| `scripts/tests/` | Pipeline helpers, CNV viewer, Nextflow utilities, workers (Python) + Bash unit tests | Python, pytest, `bc` |
| `scripts/cnv_wes_pipeline/tests/` | Standalone WES CNV caller (math, segmentation, QC, plotting) | numpy, pandas, matplotlib |
| `scripts/cnv_method_eval/tests/` | CNV method-evaluation adapters | pandas |
| `scripts/tests/test_gui.py` | PyQt5 GUI (offscreen) | PyQt5, `QT_QPA_PLATFORM=offscreen` |

```bash
pip install -r requirements.txt
bash tests/run_all.sh
```

All fixtures are synthetic. **Never add real patient data to tests.** If a fixture file is
needed, keep it small and place it under `tests/data/` (allow-listed by the hygiene test).

End-to-end runs with public data (GIAB HG002 etc.) are described in `docs/BENCHMARK_GUIDE.md`
and `nextflow run nextflow/main.nf -profile test,conda`.
