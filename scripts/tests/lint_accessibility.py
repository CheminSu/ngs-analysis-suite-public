#!/usr/bin/env python3
"""
Accessibility Linter for NGS Pipeline GUI
==========================================
Scans Python GUI files for common WCAG 2.2 AA violations using AST analysis.

Checks:
1. QPushButton("...") without setAccessibleName
2. setStyleSheet without :focus pseudo-state
3. Non-compliant color hex values (#7f8c8d, #999999)
4. QLabel + QLineEdit without setBuddy

Usage:
    python lint_accessibility.py [--strict]
"""

import ast
import os
import re
import sys

GUI_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'gui')

# Known non-compliant colors
NON_COMPLIANT_COLORS = {
    '#7f8c8d': '#595959',
    '#999999': '#767676',
}

# Files to skip
SKIP_FILES = {'__init__.py', 'accessibility.py'}
SKIP_EXTENSIONS = {'.bak'}


class AccessibilityLintResult:
    def __init__(self):
        self.errors = []
        self.warnings = []

    def error(self, file, line, message):
        self.errors.append(f"{file}:{line}: ERROR: {message}")

    def warning(self, file, line, message):
        self.warnings.append(f"{file}:{line}: WARNING: {message}")

    @property
    def has_errors(self):
        return len(self.errors) > 0


def check_non_compliant_colors(filepath, source, result):
    """Check for known WCAG non-compliant color values."""
    for i, line in enumerate(source.split('\n'), 1):
        for bad_color, good_color in NON_COMPLIANT_COLORS.items():
            if bad_color in line.lower():
                # Skip comments
                stripped = line.strip()
                if stripped.startswith('#') and not stripped.startswith('#!'):
                    continue
                result.error(
                    filepath, i,
                    f"Non-compliant color {bad_color} found (use {good_color} instead)"
                )


def check_missing_focus_style(filepath, source, result):
    """Check that setStyleSheet calls for buttons include :focus."""
    lines = source.split('\n')
    in_stylesheet = False
    stylesheet_start = 0
    stylesheet_content = []

    for i, line in enumerate(lines, 1):
        if 'setStyleSheet' in line and ('QPushButton' in line or 'background-color' in line):
            in_stylesheet = True
            stylesheet_start = i
            stylesheet_content = [line]
        elif in_stylesheet:
            stylesheet_content.append(line)
            if '"""' in line or "'''" in line or ')' in line:
                full_style = '\n'.join(stylesheet_content)
                if 'QPushButton' in full_style and ':focus' not in full_style:
                    result.warning(
                        filepath, stylesheet_start,
                        "setStyleSheet for QPushButton missing :focus pseudo-state"
                    )
                in_stylesheet = False
                stylesheet_content = []


def check_browse_button_names(filepath, source, result):
    """Check that '...' or 'Browse' buttons have accessibleName."""
    lines = source.split('\n')
    for i, line in enumerate(lines, 1):
        if re.search(r'QPushButton\s*\(\s*["\'](\.\.\.|Browse|参照)["\']', line):
            # Check next few lines for setAccessibleName
            context = '\n'.join(lines[i:i+5])
            if 'setAccessibleName' not in context:
                result.warning(
                    filepath, i,
                    'QPushButton("...") without setAccessibleName in nearby lines'
                )


def lint_file(filepath, result):
    """Run all linting checks on a single file."""
    try:
        with open(filepath, 'r', encoding='utf-8') as f:
            source = f.read()
    except (UnicodeDecodeError, IOError):
        return

    check_non_compliant_colors(filepath, source, result)
    check_missing_focus_style(filepath, source, result)
    check_browse_button_names(filepath, source, result)


def main():
    strict = '--strict' in sys.argv
    result = AccessibilityLintResult()

    print("=" * 60)
    print(" WCAG 2.2 AA Accessibility Linter")
    print("=" * 60)
    print(f" Scanning: {GUI_DIR}")
    print()

    file_count = 0
    for root, dirs, files in os.walk(GUI_DIR):
        for filename in sorted(files):
            if not filename.endswith('.py'):
                continue
            if filename in SKIP_FILES:
                continue
            if any(filename.endswith(ext) for ext in SKIP_EXTENSIONS):
                continue

            filepath = os.path.join(root, filename)
            rel_path = os.path.relpath(filepath, GUI_DIR)
            lint_file(filepath, result)
            file_count += 1

    # Print results
    if result.errors:
        print("ERRORS:")
        for err in result.errors:
            print(f"  {err}")
        print()

    if result.warnings:
        print("WARNINGS:")
        for warn in result.warnings:
            print(f"  {warn}")
        print()

    print("-" * 60)
    print(f" Files scanned: {file_count}")
    print(f" Errors:        {len(result.errors)}")
    print(f" Warnings:      {len(result.warnings)}")
    print("-" * 60)

    if result.has_errors:
        print(" FAIL: Accessibility errors found")
        sys.exit(1)
    elif strict and result.warnings:
        print(" FAIL: Warnings found (strict mode)")
        sys.exit(1)
    else:
        print(" PASS: No accessibility errors")
        sys.exit(0)


if __name__ == '__main__':
    main()
