#!/bin/bash
#############################################################################
# VEP Data and Plugin Inventory Generator
#
# Generates a comprehensive report of all available VEP plugins and data files
#############################################################################

set -e

# Output file
REPORT="/home/user/NGS/VEP_PLUGIN_INVENTORY_$(date +%Y%m%d).md"

echo "Generating VEP inventory..."
echo ""

#############################################################################
# Start report
#############################################################################
cat > "$REPORT" << 'HEADER'
# VEP Plugins and Data Inventory Report

**Generated:**
**System:** Conda environment `vep_full_env`

---

## Summary

HEADER

echo "**Generated:** $(date)" >> "$REPORT"
echo "" >> "$REPORT"

#############################################################################
# Count plugins
#############################################################################
TOTAL_PLUGINS=$(ls ~/.vep/Plugins/*.pm 2>/dev/null | wc -l)

cat >> "$REPORT" << SUMMARY
- **Total Plugins Available:** $TOTAL_PLUGINS
- **VEP Cache:** ~/.vep/
- **Reference Genome:** /home/user/NGS/reference.fa (GRCh38)

---

## Installed Perl Modules

SUMMARY

# Check Perl modules
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env || true

echo "" >> "$REPORT"
echo "| Module | Status | Version |" >> "$REPORT"
echo "|--------|--------|---------|" >> "$REPORT"

modules=(
    "Text::CSV"
    "GD"
    "DBI"
    "XML::LibXML"
    "Bio::Root::Version"
    "Math::CDF"
    "Bio::DB::BigFile"
)

for module in "${modules[@]}"; do
    if perl -M"$module" -e "print ''" 2>/dev/null; then
        VERSION=$(perl -M"$module" -e "print \$${module}::VERSION || 'N/A'" 2>/dev/null || echo "N/A")
        echo "| $module | ✅ Installed | $VERSION |" >> "$REPORT"
    else
        echo "| $module | ❌ Not installed | - |" >> "$REPORT"
    fi
done

#############################################################################
# Large annotation databases
#############################################################################
cat >> "$REPORT" << 'DATABASES'

---

## Large Annotation Databases

### AlphaMissense (Google DeepMind)

DATABASES

if [ -f "$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz" ]; then
    SIZE=$(du -h "$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz" | cut -f1)
    cat >> "$REPORT" << EOF
- **Status:** ✅ Installed
- **Location:** ~/.vep/AlphaMissense/
- **File:** AlphaMissense_hg38.tsv.gz
- **Size:** $SIZE
- **Index:** $([ -f "$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz.tbi" ] && echo "✅ Yes" || echo "❌ No")

EOF
else
    echo "- **Status:** ❌ Not installed" >> "$REPORT"
    echo "" >> "$REPORT"
fi

### dbNSFP
cat >> "$REPORT" << 'DBNSFP_HEADER'
### dbNSFP v5.1a (Comprehensive Pathogenicity Scores)

DBNSFP_HEADER

if [ -d "/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a" ]; then
    CHR_COUNT=$(ls /home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a/dbNSFP5.1a_variant.chr*.gz 2>/dev/null | wc -l)
    TOTAL_SIZE=$(du -sh /home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a 2>/dev/null | cut -f1)
    cat >> "$REPORT" << EOF
- **Status:** ✅ Installed
- **Location:** /home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a/
- **Chromosomes:** $CHR_COUNT files
- **Total Size:** $TOTAL_SIZE
- **Scores included:** SIFT, PolyPhen2, MutationTaster, FATHMM, PROVEAN, CADD, REVEL, MetaSVM, MetaLR, GERP++, phyloP, phastCons, ClinVar

EOF
else
    echo "- **Status:** ❌ Not installed" >> "$REPORT"
    echo "" >> "$REPORT"
fi

### SpliceAI
cat >> "$REPORT" << 'SPLICEAI_HEADER'
### SpliceAI (Splicing Predictions)

SPLICEAI_HEADER

if [ -f "/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz" ]; then
    SNV_SIZE=$(du -h /home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz | cut -f1)
    INDEL_SIZE=$(du -h /home/user/NGS/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz | cut -f1)
    cat >> "$REPORT" << EOF
- **Status:** ✅ Installed
- **Location:** /home/user/NGS/work/spliceai/
- **SNV file:** spliceai_scores.raw.snv.hg38.vcf.gz ($SNV_SIZE)
- **Indel file:** spliceai_scores.raw.indel.hg38.vcf.gz ($INDEL_SIZE)
- **Indices:** $([ -f "/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz.tbi" ] && echo "✅ Yes" || echo "❌ No")

EOF
else
    echo "- **Status:** ❌ Not installed" >> "$REPORT"
    echo "" >> "$REPORT"
fi

#############################################################################
# Medium databases
#############################################################################
cat >> "$REPORT" << 'MEDIUM'
---

## Medium-Size Annotation Files

### LoFtool (Loss-of-Function Intolerance)

MEDIUM

if [ -f "$HOME/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt" ]; then
    SIZE=$(du -h "$HOME/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt" | cut -f1)
    cat >> "$REPORT" << EOF
- **Status:** ✅ Installed
- **Location:** ~/NGS/tools/ensembl-vep/.vep/PluginData/
- **Size:** $SIZE

EOF
else
    echo "- **Status:** ❌ Not installed" >> "$REPORT"
    echo "" >> "$REPORT"
fi

### gnomAD Constraint
cat >> "$REPORT" << 'GNOMAD_HEADER'
### gnomAD Constraint Metrics v4.1 (pLI / LOEUF)

GNOMAD_HEADER

if [ -f "$HOME/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" ]; then
    SIZE=$(du -h "$HOME/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" | cut -f1)
    cat >> "$REPORT" << EOF
- **Status:** ✅ Installed
- **Location:** ~/.vep/gnomAD/
- **File:** gnomad.v4.1.constraint_metrics.tsv
- **Size:** $SIZE
- **Metrics:** pLI, LOEUF, gene constraint scores

EOF
else
    echo "- **Status:** ❌ Not installed" >> "$REPORT"
    echo "" >> "$REPORT"
fi

### MaxEntScan
cat >> "$REPORT" << 'MAXENT_HEADER'
### MaxEntScan (Splice Site Strength)

MAXENT_HEADER

if [ -d "$HOME/.vep/MaxEntScan" ]; then
    cat >> "$REPORT" << EOF
- **Status:** ✅ Installed
- **Location:** ~/.vep/MaxEntScan/
- **Files:** score3.pl, score5.pl
- **Purpose:** Calculate splice site strength scores

EOF
else
    echo "- **Status:** ❌ Not installed" >> "$REPORT"
    echo "" >> "$REPORT"
fi

#############################################################################
# Available plugins by category
#############################################################################
cat >> "$REPORT" << 'PLUGINS_HEADER'
---

## Available VEP Plugins

### Data-Independent Plugins (Ready to Use)

These plugins work without additional data files:

PLUGINS_HEADER

# List data-independent plugins
cat >> "$REPORT" << 'READY_PLUGINS'
1. **Blosum62** - Amino acid substitution scores
2. **CSN** - Clinical Sequencing Nomenclature
3. **SingleLetterAA** - Single letter amino acid notation
4. **TSSDistance** - Distance from transcription start site
5. **NMD** - Nonsense-mediated decay prediction
6. **HGVSIntronOffset** - HGVS intron offset notation
7. **HGVSReferenceBase** - HGVS reference base
8. **Downstream** - Downstream gene annotations
9. **SpliceRegion** - Splice region annotations
10. **NearestExonJB** - Nearest exon junction boundary
11. **NonSynonymousFilter** - Filter non-synonymous variants
12. **CCDSFilter** - CCDS transcript filter
13. **RankFilter** - Rank-based filtering

### Data-Dependent Plugins (Ready with Downloaded Data)

READY_PLUGINS

echo "" >> "$REPORT"

# Check which data-dependent plugins are ready
if [ -f "$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz" ]; then
    echo "14. ✅ **AlphaMissense** - AI pathogenicity prediction" >> "$REPORT"
else
    echo "14. ❌ **AlphaMissense** - AI pathogenicity prediction (data missing)" >> "$REPORT"
fi

if [ -d "/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a" ]; then
    echo "15. ✅ **dbNSFP** - Comprehensive pathogenicity scores" >> "$REPORT"
else
    echo "15. ❌ **dbNSFP** - Comprehensive pathogenicity scores (data missing)" >> "$REPORT"
fi

if [ -f "/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz" ]; then
    echo "16. ✅ **SpliceAI** - Splicing predictions" >> "$REPORT"
else
    echo "16. ❌ **SpliceAI** - Splicing predictions (data missing)" >> "$REPORT"
fi

if [ -f "$HOME/NGS/tools/ensembl-vep/.vep/PluginData/LoFtool_scores.txt" ]; then
    echo "17. ✅ **LoFtool** - Loss-of-function intolerance" >> "$REPORT"
else
    echo "17. ❌ **LoFtool** - Loss-of-function intolerance (data missing)" >> "$REPORT"
fi

if [ -f "$HOME/.vep/gnomAD/gnomad.v4.1.constraint_metrics.tsv" ]; then
    echo "18. ✅ **pLI** - Probability of LoF intolerance" >> "$REPORT"
    echo "19. ✅ **LOEUF** - Loss-of-function observed/expected ratio" >> "$REPORT"
else
    echo "18. ❌ **pLI** - Probability of LoF intolerance (data missing)" >> "$REPORT"
    echo "19. ❌ **LOEUF** - Loss-of-function observed/expected ratio (data missing)" >> "$REPORT"
fi

if [ -d "$HOME/.vep/MaxEntScan" ]; then
    echo "20. ✅ **MaxEntScan** - Splice site strength scores" >> "$REPORT"
else
    echo "20. ❌ **MaxEntScan** - Splice site strength scores (data missing)" >> "$REPORT"
fi

#############################################################################
# All available plugin files
#############################################################################
cat >> "$REPORT" << 'ALL_PLUGINS'

### All Available Plugin Files

The following plugin modules are installed in ~/.vep/Plugins/:

ALL_PLUGINS

echo "" >> "$REPORT"
echo "\`\`\`" >> "$REPORT"
ls -1 ~/.vep/Plugins/*.pm | xargs -n 1 basename | sed 's/.pm$//' | column | head -80
echo "\`\`\`" >> "$REPORT"
echo "" >> "$REPORT"

#############################################################################
# Usage example
#############################################################################
cat >> "$REPORT" << 'USAGE'

---

## Usage Examples

### Run VEP with all available plugins:

```bash
bash /home/user/NGS/scripts/run_vep_ultimate.sh input.vcf output_prefix
```

### Run VEP with specific plugins:

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda activate vep_full_env

perl /home/user/NGS/tools/ensembl-vep/vep \
  -i input.vcf \
  -o output.txt \
  --offline \
  --cache \
  --fasta /home/user/NGS/reference.fa \
  --assembly GRCh38 \
  --plugin AlphaMissense,file=$HOME/.vep/AlphaMissense/AlphaMissense_hg38.tsv.gz \
  --plugin dbNSFP,/home/user/NGS/work/annotation/dbNSFP5.1/dbNSFP5.1a/dbNSFP5.1a_variant.chr%s.gz,ALL \
  --plugin SpliceAI,snv=/home/user/NGS/work/spliceai/spliceai_scores.raw.snv.hg38.vcf.gz,indel=/home/user/NGS/work/spliceai/spliceai_scores.raw.indel.hg38.vcf.gz \
  --everything
```

---

## Next Steps

### Optional Downloads

These databases can be downloaded for additional annotations:

1. **CADD** (~80GB) - Combined Annotation Dependent Depletion
   ```bash
   bash ~/.vep/PluginData/download_CADD.sh
   ```

2. **REVEL** (~1GB) - Rare Exome Variant Ensemble Learner
   - Requires registration: https://sites.google.com/site/revelgenomics/

3. **dbscSNV** (~1GB) - Database for splicing variants
   - http://www.liulab.science/dbscsnv.html

---

**Report Generated:** $(date)
**System:** $(uname -a)
USAGE

echo ""
echo "✅ Inventory report generated: $REPORT"
echo ""
cat "$REPORT" | head -50
echo ""
echo "..."
echo ""
echo "Full report saved to: $REPORT"
