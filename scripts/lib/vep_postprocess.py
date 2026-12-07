#!/usr/bin/env python3
"""
VEP Post-Processing Module
Handles VCF to TSV conversion with enhanced annotations
"""

import gzip
import sys
import logging
from typing import List, Dict, Optional, Tuple
from pathlib import Path

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


class VEPPostProcessor:
    """Post-process VEP annotated VCF files"""

    def __init__(self, vcf_path: str):
        """
        Initialize post-processor

        Args:
            vcf_path: Path to VEP annotated VCF file
        """
        self.vcf_path = Path(vcf_path)
        self.csq_format: List[str] = []
        self.pred_fields = [
            'SIFT_pred', 'SIFT4G_pred', 'AlphaMissense_pred',
            'MetaSVM_pred', 'MetaLR_pred', 'MetaRNN_pred',
            'M-CAP_pred', 'Aloft_pred', 'PrimateAI_pred',
            'fathmm-XF_coding_pred', 'MutationTaster_model'
        ]

    def _open_vcf(self):
        """Open VCF file (handles gzipped or plain)"""
        if self.vcf_path.suffix == '.gz':
            return gzip.open(self.vcf_path, 'rt', encoding='utf-8')
        return open(self.vcf_path, 'r', encoding='utf-8')

    def extract_csq_format(self) -> List[str]:
        """Extract CSQ format from VCF header"""
        logger.info(f"Reading VCF: {self.vcf_path}")

        with self._open_vcf() as f:
            for line in f:
                if line.startswith('##INFO=<ID=CSQ'):
                    format_start = line.find('Format: ') + 8
                    format_end = line.find('">')
                    if format_start > 7 and format_end > format_start:
                        self.csq_format = line[format_start:format_end].split('|')
                        self.csq_field_idx = {f: i for i, f in enumerate(self.csq_format)}
                        logger.info(f"Found {len(self.csq_format)} CSQ fields")
                        return self.csq_format

        logger.error("Could not find CSQ format in VCF header")
        raise ValueError("CSQ format not found in VCF header")

    def calculate_meta_vote(self, csq_values: List[str]) -> str:
        """
        Calculate meta-vote from multiple prediction scores

        Args:
            csq_values: List of CSQ field values

        Returns:
            String in format "pathogenic_count/total_count"
        """
        pathogenic_patterns = {
            'D', 'P', 'disease_causing',
            'disease_causing_automatic', 'pathogenic'
        }

        pathogenic_count = 0
        total_preds = 0

        for field in self.pred_fields:
            idx = self.csq_field_idx.get(field)
            if idx is not None:
                if idx < len(csq_values) and csq_values[idx]:
                    pred_val = csq_values[idx]
                    total_preds += 1

                    # Check if pathogenic
                    if any(p in pred_val for p in pathogenic_patterns):
                        pathogenic_count += 1

        return f"{pathogenic_count}/{total_preds}" if total_preds > 0 else "0/0"

    def calculate_traffic_light(self, csq_values: List[str]) -> str:
        """
        Calculate traffic light color based on REVEL score

        Args:
            csq_values: List of CSQ field values

        Returns:
            Color code: RED, YELLOW, ORANGE, GREEN, or empty string
        """
        revel_idx = self.csq_field_idx.get('REVEL_score')
        if revel_idx is None:
            return ""

        if revel_idx >= len(csq_values):
            return ""

        revel_str = csq_values[revel_idx]

        if not revel_str or revel_str == '.':
            return ""

        try:
            # Handle multiple REVEL scores (take max)
            revel_scores = [
                float(x) for x in revel_str.replace('; ', ';').split(';')
                if x and x != '.'
            ]

            if not revel_scores:
                return ""

            revel_score = max(revel_scores)

            # Traffic light thresholds
            if revel_score >= 0.75:
                return "RED"
            elif revel_score >= 0.5:
                return "YELLOW"
            elif revel_score >= 0.25:
                return "ORANGE"
            else:
                return "GREEN"

        except (ValueError, AttributeError):
            return "UNKNOWN"

    def generate_alphafold_link(self, csq_values: List[str]) -> str:
        """
        Generate AlphaFold structure link from UniProt ID

        Args:
            csq_values: List of CSQ field values

        Returns:
            AlphaFold URL or empty string
        """
        uniprot_idx = self.csq_field_idx.get('SWISSPROT')
        if uniprot_idx is None:
            return ""

        if uniprot_idx >= len(csq_values):
            return ""

        uniprot_id = csq_values[uniprot_idx]

        if not uniprot_id or uniprot_id == '.':
            return ""

        # Take first ID if multiple, remove isoform suffix
        uniprot_id = uniprot_id.split('; ')[0].split('-')[0]

        return f"https://alphafold.ebi.ac.uk/entry/{uniprot_id}"

    def process_vcf_to_tsv(self, output_tsv: str) -> int:
        """
        Convert VCF to TSV with enhanced annotations

        Args:
            output_tsv: Output TSV file path

        Returns:
            Number of rows written
        """
        if not self.csq_format:
            self.extract_csq_format()

        logger.info(f"Processing VCF to TSV: {output_tsv}")

        row_count = 0

        with self._open_vcf() as vcf_in, \
             open(output_tsv, 'w', encoding='utf-8') as tsv_out:

            # Write header
            header_cols = (
                ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER'] +
                self.csq_format +
                ['Meta_vote', 'Traffic_light', 'AlphaFold_link']
            )
            tsv_out.write('\t'.join(header_cols) + '\n')

            # Process variants
            for line in vcf_in:
                if line.startswith('#'):
                    continue

                fields = line.strip().split('\t')
                if len(fields) < 8:
                    continue

                chrom, pos, vid, ref, alt, qual, filt = fields[:7]
                info = fields[7]

                # Extract CSQ data
                csq_data = None
                for info_field in info.split(';'):
                    if info_field.startswith('CSQ='):
                        csq_data = info_field[4:]
                        break

                if not csq_data:
                    continue

                # Multi-allelic対応: ALTアレルをリスト化
                alt_alleles = alt.split(',')

                # ALLELE_NUMフィールドの位置を取得（VEP出力に含まれる場合）
                allele_num_idx = self.csq_field_idx.get('ALLELE_NUM', -1)

                # Process each annotation with ALT allele tracking
                for annotation in csq_data.split(','):
                    csq_values = annotation.split('|')

                    # ALLELE_NUMでどのALTアレルに対応するか追跡
                    matched_alt = alt
                    if allele_num_idx >= 0 and allele_num_idx < len(csq_values):
                        try:
                            anum = int(csq_values[allele_num_idx])
                            if 1 <= anum <= len(alt_alleles):
                                matched_alt = alt_alleles[anum - 1]
                        except (ValueError, IndexError):
                            pass

                    # Clean values (replace & with semicolon)
                    csq_values_clean = [
                        v.replace('&', '; ') if v else ''
                        for v in csq_values
                    ]

                    # Calculate enhanced annotations (use raw values for computation)
                    meta_vote = self.calculate_meta_vote(csq_values)
                    traffic_light = self.calculate_traffic_light(csq_values)
                    alphafold_link = self.generate_alphafold_link(csq_values)

                    # Write row (ALTはマッチしたアレルを使用)
                    row = (
                        [chrom, pos, vid, ref, matched_alt, qual, filt] +
                        csq_values_clean +
                        [meta_vote, traffic_light, alphafold_link]
                    )
                    tsv_out.write('\t'.join(row) + '\n')
                    row_count += 1

        logger.info(f"Wrote {row_count} rows with enhanced annotations")
        return row_count

    def compress_tsv(self, tsv_path: str) -> str:
        """
        Compress TSV file with gzip

        Args:
            tsv_path: Path to TSV file

        Returns:
            Path to compressed file
        """
        import subprocess

        logger.info(f"Compressing TSV: {tsv_path}")

        result = subprocess.run(
            ['gzip', '-f', tsv_path],
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            logger.error(f"Failed to compress TSV: {result.stderr}")
            raise RuntimeError("TSV compression failed")

        compressed_path = f"{tsv_path}.gz"
        logger.info(f"TSV compressed: {compressed_path}")

        return compressed_path


def main():
    """Main entry point"""
    if len(sys.argv) != 3:
        print("Usage: vep_postprocess.py <input_vcf> <output_tsv>", file=sys.stderr)
        sys.exit(1)

    vcf_file = sys.argv[1]
    output_tsv = sys.argv[2]

    try:
        processor = VEPPostProcessor(vcf_file)
        row_count = processor.process_vcf_to_tsv(output_tsv)

        print(f"\nEnhancement complete!")
        print(f"Rows written: {row_count}")
        print("New columns added:")
        print("  - Meta_vote: Pathogenic prediction count")
        print("  - Traffic_light: RED/YELLOW/ORANGE/GREEN based on REVEL")
        print("  - AlphaFold_link: Protein structure URL")

    except Exception as e:
        logger.error(f"Post-processing failed: {e}")
        sys.exit(1)


if __name__ == '__main__':
    main()
