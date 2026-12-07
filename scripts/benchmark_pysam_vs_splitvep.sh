#!/bin/bash
# Benchmark: pysam vs bcftools +split-vep

INPUT_VCF="/home/user/NGS/results/test6/gatk/vep/trio_af_filtered.vcf.gz"
OUTPUT_DIR="/tmp/benchmark_$$"
mkdir -p "$OUTPUT_DIR"

echo "=========================================="
echo "Benchmark: pysam vs bcftools +split-vep"
echo "=========================================="
echo "Input VCF: $INPUT_VCF"
echo "Output dir: $OUTPUT_DIR"
echo ""

# Count variants
VARIANT_COUNT=$(bcftools view -H "$INPUT_VCF" 2>/dev/null | wc -l)
echo "Total variants: $VARIANT_COUNT"
echo ""

# Test 1: bcftools +split-vep (AlphaMissense)
echo "Test 1: bcftools +split-vep (AlphaMissense)"
echo "-------------------------------------------"
START_TIME=$(date +%s.%N)
bcftools +split-vep \
    -c am_pathogenicity:String \
    -i 'am_pathogenicity=="pathogenic" || am_pathogenicity=="likely_pathogenic"' \
    "$INPUT_VCF" -o "$OUTPUT_DIR/splitvep_am.vcf.gz" 2>/dev/null
END_TIME=$(date +%s.%N)
SPLITVEP_TIME=$(echo "$END_TIME - $START_TIME" | bc)
SPLITVEP_COUNT=$(bcftools view -H "$OUTPUT_DIR/splitvep_am.vcf.gz" 2>/dev/null | wc -l)
echo "Time: ${SPLITVEP_TIME} seconds"
echo "Variants extracted: $SPLITVEP_COUNT"
echo ""

# Test 2: pysam (AlphaMissense) - simplified test
echo "Test 2: pysam (AlphaMissense) - simplified"
echo "-------------------------------------------"
cat > "$OUTPUT_DIR/test_pysam.py" << 'PYTHON_EOF'
import sys
import pysam
import time

input_vcf = sys.argv[1]
output_vcf = sys.argv[2]

start_time = time.time()
vcf_in = pysam.VariantFile(input_vcf)
vcf_out = pysam.VariantFile(output_vcf, 'w', header=vcf_in.header)

count = 0
for variant in vcf_in:
    csq = variant.info.get('CSQ', '')
    if csq:
        # Simple check for am_pathogenicity
        if 'am_pathogenicity' in str(csq):
            csq_str = str(csq)
            if 'pathogenic' in csq_str.lower():
                vcf_out.write(variant)
                count += 1

vcf_in.close()
vcf_out.close()
end_time = time.time()

print(f"Time: {end_time - start_time:.2f} seconds")
print(f"Variants extracted: {count}")
PYTHON_EOF

START_TIME=$(date +%s.%N)
python3 "$OUTPUT_DIR/test_pysam.py" "$INPUT_VCF" "$OUTPUT_DIR/pysam_am.vcf" 2>&1 | grep -E "Time|Variants"
END_TIME=$(date +%s.%N)
PYSAM_TIME=$(echo "$END_TIME - $START_TIME" | bc)
PYSAM_COUNT=$(bcftools view -H "$OUTPUT_DIR/pysam_am.vcf" 2>/dev/null | wc -l 2>/dev/null || echo "0")
echo ""

# Summary
echo "=========================================="
echo "Summary"
echo "=========================================="
echo "bcftools +split-vep: ${SPLITVEP_TIME} seconds ($SPLITVEP_COUNT variants)"
echo "pysam:              ${PYSAM_TIME} seconds ($PYSAM_COUNT variants)"
echo ""

if (( $(echo "$SPLITVEP_TIME < $PYSAM_TIME" | bc -l) )); then
    SPEEDUP=$(echo "scale=2; $PYSAM_TIME / $SPLITVEP_TIME" | bc)
    echo "bcftools +split-vep is ${SPEEDUP}x faster"
else
    SPEEDUP=$(echo "scale=2; $SPLITVEP_TIME / $PYSAM_TIME" | bc)
    echo "pysam is ${SPEEDUP}x faster"
fi

# Cleanup
rm -rf "$OUTPUT_DIR"


















