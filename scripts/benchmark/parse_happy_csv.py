#!/usr/bin/env python3
"""Parse hap.py summary.csv into a standardized benchmark JSON."""

import argparse
import csv
import json
import sys
from datetime import datetime


def parse_happy_csv(input_file):
    """Parse hap.py summary.csv and return structured metrics."""
    metrics = {
        "tool": "hap.py",
        "date": datetime.now().isoformat(),
        "metrics": {}
    }

    with open(input_file, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            variant_type = row.get('Type', 'UNKNOWN')
            filter_status = row.get('Filter', 'ALL')

            if filter_status != 'ALL':
                continue

            key = variant_type  # SNP, INDEL
            metrics["metrics"][key] = {
                "truth_total": int(row.get('TRUTH.TOTAL', 0)),
                "truth_tp": int(row.get('TRUTH.TP', 0)),
                "truth_fn": int(row.get('TRUTH.FN', 0)),
                "query_total": int(row.get('QUERY.TOTAL', 0)),
                "query_tp": int(row.get('QUERY.TP', 0)),
                "query_fp": int(row.get('QUERY.FP', 0)),
                "recall": float(row.get('METRIC.Recall', 0)),
                "precision": float(row.get('METRIC.Precision', 0)),
                "f1_score": float(row.get('METRIC.F1_Score', 0)),
                "frac_na": float(row.get('METRIC.Frac_NA', 0)),
            }

    return metrics


def main():
    parser = argparse.ArgumentParser(description='Parse hap.py summary CSV')
    parser.add_argument('--input', required=True, help='hap.py summary.csv')
    parser.add_argument('--output', required=True, help='Output JSON file')
    args = parser.parse_args()

    try:
        metrics = parse_happy_csv(args.input)
        with open(args.output, 'w') as f:
            json.dump(metrics, f, indent=2)
        print(f"[parse_happy] Written to {args.output}")
    except Exception as e:
        print(f"[ERROR] Failed to parse {args.input}: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
