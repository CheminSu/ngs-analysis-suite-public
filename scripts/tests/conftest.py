"""Shared test configuration and fixtures for NGS pipeline tests."""

import os
import sys

# ─── Path setup (centralized, replaces per-file sys.path hacks) ──────────────
PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SCRIPTS_DIR = os.path.join(PROJECT_ROOT, 'scripts')
GUI_DIR = os.path.join(SCRIPTS_DIR, 'gui')

# Add paths only if not already present
for path in [PROJECT_ROOT, SCRIPTS_DIR, GUI_DIR]:
    if path not in sys.path:
        sys.path.insert(0, path)

# ─── Test data paths ─────────────────────────────────────────────────────────
TEST_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
BENCHMARK_DATA_DIR = os.path.join(TEST_DATA_DIR, 'benchmark')


def pytest_configure(config):
    """Register custom markers."""
    config.addinivalue_line("markers", "gui: marks tests that require GUI (PyQt5)")
    config.addinivalue_line("markers", "slow: marks slow tests")
    config.addinivalue_line("markers", "benchmark: marks benchmark tests")
    config.addinivalue_line("markers", "e2e: marks end-to-end tests")
    config.addinivalue_line("markers", "accessibility: marks accessibility tests")
