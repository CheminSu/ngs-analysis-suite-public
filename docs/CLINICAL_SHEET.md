# Clinical_sheet — Singleton Pipeline v2

A simplified, single-sheet clinical Excel report focused on variants that are
actionable for interpretation, generated automatically by Singleton Pipeline v2.

## What it contains

Only variants **inside an exon** or **within ±10 bp of an exon boundary**
(near-splice region). Everything deep-intronic / intergenic is dropped, keeping
the sheet small and reviewable.

**DeepVariant + GATK are combined** into one sheet: variants are unioned by
`chrom:pos:ref:alt` and a **Caller** column marks each as `DV`, `GATK`, or `BOTH`
(BOTH = concordant, highest confidence). **ToMMo 61KJPN** Japanese allele
frequency is filled by tabix lookup when the VEP CSQ lacks the ToMMo field.

| Section | Columns |
|---|---|
| 基本情報 / Basic | Chr, Pos, rsID, Ref, Alt, Gene, Consequence, HGVSc, HGVSp, EXON, Zygosity, **Caller** |
| QC / Depth | Depth(DP), GQ, VAF/AB, Qual, Filter |
| 有害性 / Deleteriousness | CADD, REVEL, AlphaMissense, SpliceAI |
| 集団頻度 / Frequency | gnomAD_AF, ToMMo_AF (Japanese) |
| 臨床DB / Clinical DB | ClinVar (+ disease), HGMD (+ phenotype), OMIM (+ disease) |

Rows whose ClinVar significance is Pathogenic/Likely-pathogenic are highlighted.

## How the exon ±10 bp filter works

For each variant the most clinically relevant transcript is selected
(MANE_SELECT > MANE_PLUS_CLINICAL > CANONICAL > highest IMPACT), then:

1. **Exonic** — VEP `EXON` field is non-empty → kept.
2. **Near-splice** — intronic, but the HGVSc offset (`c.###+N` / `c.###-N`)
   satisfies `|N| ≤ pad` → kept.
3. **Splice consequence** — `splice_donor` / `splice_acceptor` /
   `splice_region` in the consequence → kept.

`pad` defaults to 10 bp (`--pad` / `params.clinical_sheet_pad`).

## Where the annotations come from

All columns are read out of the VEP CSQ / INFO produced by `VEP_ANNOTATE`
(`modules/local/vep_annotate.nf`):

- CADD → `CADD_phred` (dbNSFP / CADD plugin)
- REVEL → `REVEL_score` (dbNSFP)
- AlphaMissense → `AlphaMissense_score` + `AlphaMissense_pred` (dbNSFP)
- SpliceAI → `SpliceAI_pred_DS_*` (SpliceAI plugin, max delta score)
- gnomAD → `gnomAD4.1_joint_AF` / `gnomADg_AF` / `gnomADe_AF`
- ToMMo → `ToMMo_AF` (custom 54/61KJPN annotation)
- ClinVar → `ClinVar_CLNSIG` / `ClinVar_CLNDN` (custom)
- HGMD → `HGMD_CLASS` / `HGMD_PHEN` (custom)
- OMIM → `OMIM_id` / `Disease_description` (dbNSFP_gene)

Missing sources simply leave the corresponding cell blank.

## ToMMo AF fill

ToMMo 61KJPN (Japanese) allele frequency comes from either:

1. the VEP CSQ `ToMMo_AF` custom field (when `params.tommo_vcf` was set at VEP time), or
2. a direct **tabix lookup** into the ToMMo 61KJPN VCF (`--tommo-vcf`), matching
   `chrom:pos:ref:alt` (multi-allelic aware, chrom-prefix tolerant).

This means the sheet gets ToMMo AF even for VCFs that were VEP-annotated without
the ToMMo custom track.

## Pipeline wiring

- Process: `modules/local/clinical_sheet.nf` (`CLINICAL_SHEET`) — inputs the
  **full VEP VCFs** (pre-AF-filter) of both callers + the ToMMo VCF.
- Called in `workflows/singleton_v2/main.nf`, joining `DV_DOWNSTREAM.out.vep_vcf`
  and `GATK_DOWNSTREAM.out.vep_vcf`, guarded by `params.run_clinical_sheet`.
- Published to `${params.outdir}/excel/*_Clinical_sheet.xlsx`.

## Run the generator standalone

```bash
# combined DV + GATK, with ToMMo lookup
python3 scripts/clinical_sheet.py --out sample_Clinical_sheet.xlsx \
    --vcf DV=sample_dv_vep.vcf.gz --vcf GATK=sample_gatk_vep.vcf.gz \
    --tommo-vcf tommo-61kjpn-...-snvindel-af-all.vcf.gz --pad 10

# legacy single-VCF form still works
python3 scripts/clinical_sheet.py sample_vep.vcf.gz sample_Clinical_sheet.xlsx --pad 10
```

Requires `pysam` and `openpyxl`.

## GUI

The Singleton v2 GUI (`workflows/singleton_v2/singleton_gui.py`) has:
- a **Clinical_sheet** module checkbox (Options tab) toggling `--run_clinical_sheet`;
- a **「Clinical_sheet生成」** button (Run tab) that regenerates the combined
  DV+GATK+ToMMo sheet from an existing `Result/` directory without rerunning the
  whole pipeline.
