#!/usr/bin/env python3
"""Tests for benchmark utilities."""

import json
import os
import sys
import tempfile
import unittest

# Add scripts directory to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

DATA_DIR = os.path.join(os.path.dirname(__file__), 'data', 'benchmark')


class TestBenchmarkDataExists(unittest.TestCase):
    """Test that benchmark test data files exist."""

    def test_mini_truth_vcf_exists(self):
        self.assertTrue(os.path.isfile(os.path.join(DATA_DIR, 'mini_truth.vcf')))

    def test_mini_query_vcf_exists(self):
        self.assertTrue(os.path.isfile(os.path.join(DATA_DIR, 'mini_query.vcf')))

    def test_mini_regions_bed_exists(self):
        self.assertTrue(os.path.isfile(os.path.join(DATA_DIR, 'mini_regions.bed')))


class TestParseHappyCsv(unittest.TestCase):
    """Test hap.py CSV parser."""

    def setUp(self):
        self.csv_content = (
            "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,"
            "QUERY.TOTAL,QUERY.TP,QUERY.FP,"
            "METRIC.Recall,METRIC.Precision,METRIC.Frac_NA,METRIC.F1_Score\n"
            "SNP,ALL,100,95,5,98,95,3,0.9500,0.9694,0.0000,0.9596\n"
            "INDEL,ALL,50,45,5,48,45,3,0.9000,0.9375,0.0000,0.9184\n"
            "SNP,PASS,90,88,2,89,88,1,0.9778,0.9888,0.0000,0.9833\n"
        )

    def test_parse_csv(self):
        from benchmark.parse_happy_csv import parse_happy_csv

        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
            f.write(self.csv_content)
            f.flush()

            result = parse_happy_csv(f.name)

        os.unlink(f.name)

        self.assertEqual(result['tool'], 'hap.py')
        self.assertIn('SNP', result['metrics'])
        self.assertIn('INDEL', result['metrics'])
        self.assertEqual(result['metrics']['SNP']['truth_total'], 100)
        self.assertEqual(result['metrics']['SNP']['truth_tp'], 95)
        self.assertAlmostEqual(result['metrics']['SNP']['recall'], 0.95)
        self.assertAlmostEqual(result['metrics']['SNP']['precision'], 0.9694, places=3)

    def test_parse_csv_filters_pass_only(self):
        """Only ALL filter rows should be included."""
        from benchmark.parse_happy_csv import parse_happy_csv

        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
            f.write(self.csv_content)
            f.flush()

            result = parse_happy_csv(f.name)

        os.unlink(f.name)

        # Should have SNP (ALL) and INDEL (ALL), not SNP (PASS)
        self.assertEqual(len(result['metrics']), 2)

    def test_output_json(self):
        from benchmark.parse_happy_csv import parse_happy_csv

        with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as csv_f:
            csv_f.write(self.csv_content)
            csv_f.flush()

            result = parse_happy_csv(csv_f.name)

        os.unlink(csv_f.name)

        with tempfile.NamedTemporaryFile(mode='w', suffix='.json', delete=False) as json_f:
            json.dump(result, json_f, indent=2)

        # Verify JSON is valid
        with open(json_f.name) as f:
            loaded = json.load(f)

        os.unlink(json_f.name)

        self.assertEqual(loaded['tool'], 'hap.py')
        self.assertIn('metrics', loaded)


class TestMiniVcfContent(unittest.TestCase):
    """Validate mini VCF test data content."""

    def _count_variants(self, vcf_path):
        count = 0
        with open(vcf_path) as f:
            for line in f:
                if not line.startswith('#'):
                    count += 1
        return count

    def test_truth_has_20_variants(self):
        self.assertEqual(self._count_variants(os.path.join(DATA_DIR, 'mini_truth.vcf')), 20)

    def test_query_has_20_variants(self):
        self.assertEqual(self._count_variants(os.path.join(DATA_DIR, 'mini_query.vcf')), 20)

    def test_regions_bed_format(self):
        with open(os.path.join(DATA_DIR, 'mini_regions.bed')) as f:
            line = f.readline().strip()
        parts = line.split('\t')
        self.assertEqual(len(parts), 3)
        self.assertEqual(parts[0], 'chr21')


if __name__ == '__main__':
    unittest.main()
