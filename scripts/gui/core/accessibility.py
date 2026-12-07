#!/usr/bin/env python3
"""
WCAG 2.2 AA Accessibility Utilities
====================================
Provides contrast calculation, label association, focus management,
and accessible widget helpers for PyQt5 GUIs.
"""

import math

from PyQt5.QtWidgets import QWidget, QLabel, QLineEdit, QPushButton, QFrame
from PyQt5.QtCore import Qt
from PyQt5.QtGui import QColor


# ═══════════════════════════════════════════════════════════════════════════════
# Color & Contrast Utilities (WCAG 2.x compliant)
# ═══════════════════════════════════════════════════════════════════════════════

# WCAG AA non-compliant colors and their replacements
WCAG_COLOR_REPLACEMENTS = {
    '#7f8c8d': '#595959',   # Gray text: 3.5:1 → 7.0:1
    '#999999': '#767676',   # Light gray: 2.85:1 → 4.54:1
}


def srgb_to_linear(value):
    """Convert an sRGB channel (0-255) to linear luminance component."""
    v = value / 255.0
    if v <= 0.04045:
        return v / 12.92
    return ((v + 0.055) / 1.055) ** 2.4


def relative_luminance(r, g, b):
    """Calculate WCAG 2.x relative luminance from RGB (0-255)."""
    return 0.2126 * srgb_to_linear(r) + 0.7152 * srgb_to_linear(g) + 0.0722 * srgb_to_linear(b)


def wcag_contrast_ratio(color1, color2):
    """Calculate WCAG contrast ratio between two hex colors.

    Args:
        color1: Hex color string (e.g., '#ffffff')
        color2: Hex color string (e.g., '#000000')

    Returns:
        Contrast ratio as float (1.0 to 21.0)
    """
    c1 = color1.lstrip('#')
    c2 = color2.lstrip('#')

    r1, g1, b1 = int(c1[0:2], 16), int(c1[2:4], 16), int(c1[4:6], 16)
    r2, g2, b2 = int(c2[0:2], 16), int(c2[2:4], 16), int(c2[4:6], 16)

    l1 = relative_luminance(r1, g1, b1)
    l2 = relative_luminance(r2, g2, b2)

    lighter = max(l1, l2)
    darker = min(l1, l2)

    return (lighter + 0.05) / (darker + 0.05)


def meets_aa_normal(color1, color2):
    """Check if two colors meet WCAG AA for normal text (4.5:1)."""
    return wcag_contrast_ratio(color1, color2) >= 4.5


def meets_aa_large(color1, color2):
    """Check if two colors meet WCAG AA for large text (3.0:1)."""
    return wcag_contrast_ratio(color1, color2) >= 3.0


def ensure_aa_contrast(foreground, background='#ffffff'):
    """Darken foreground color until it meets WCAG AA against background.

    Returns the adjusted hex color.
    """
    if meets_aa_normal(foreground, background):
        return foreground

    c = foreground.lstrip('#')
    r, g, b = int(c[0:2], 16), int(c[2:4], 16), int(c[4:6], 16)

    # Progressively darken by 5% until AA compliance
    for _ in range(50):
        r = max(0, int(r * 0.95))
        g = max(0, int(g * 0.95))
        b = max(0, int(b * 0.95))
        new_color = f'#{r:02x}{g:02x}{b:02x}'
        if meets_aa_normal(new_color, background):
            return new_color

    return '#000000'  # Fallback to black


def fix_known_colors(hex_color):
    """Replace known non-compliant colors with WCAG AA alternatives."""
    return WCAG_COLOR_REPLACEMENTS.get(hex_color.lower(), hex_color)


# ═══════════════════════════════════════════════════════════════════════════════
# Widget Accessibility Helpers
# ═══════════════════════════════════════════════════════════════════════════════

def set_accessible_label(label, widget, text=None):
    """Associate a QLabel with its input widget using setBuddy().

    Args:
        label: QLabel instance
        widget: Input widget (QLineEdit, QComboBox, etc.)
        text: Optional accessible name override
    """
    label.setBuddy(widget)
    if text:
        widget.setAccessibleName(text)
    elif label.text():
        widget.setAccessibleName(label.text().replace(':', '').strip())


def make_button_accessible(button, name=None, description=None):
    """Add accessibility attributes to a QPushButton.

    Args:
        button: QPushButton instance
        name: Accessible name (e.g., "BAMファイルを参照")
        description: Accessible description
    """
    if name:
        button.setAccessibleName(name)
    elif button.text() in ('...', '参照', 'Browse'):
        button.setAccessibleName('ファイルを参照')
    if description:
        button.setAccessibleDescription(description)


def make_card_accessible(card, name, description='', focusable=True):
    """Set up accessibility for a clickable card widget.

    Args:
        card: QFrame/QWidget subclass
        name: Accessible name for screen readers
        description: Accessible description
        focusable: Whether to enable keyboard focus
    """
    card.setAccessibleName(name)
    if description:
        card.setAccessibleDescription(description)
        card.setToolTip(f"{name}\n{description}")
    if focusable:
        card.setFocusPolicy(Qt.StrongFocus)


def add_focus_style(stylesheet, selector='QPushButton'):
    """Add :focus pseudo-state to a stylesheet string.

    Args:
        stylesheet: Existing CSS string
        selector: Widget selector to add focus to

    Returns:
        Updated stylesheet with focus indicator
    """
    focus_rule = f"""
    {selector}:focus {{
        outline: 3px solid #E69F00;
        outline-offset: 2px;
    }}"""

    return stylesheet + focus_rule


# ═══════════════════════════════════════════════════════════════════════════════
# Color-Independent Information Helpers
# ═══════════════════════════════════════════════════════════════════════════════

# Relatedness level text labels (for family_analysis_gui)
RELATEDNESS_LABELS = {
    'pass': 'PASS',
    'high': '高 (High)',
    'medium': '中 (Medium)',
    'low': '低 (Low)',
}

# Ranking labels (for result_summary_gui)
RANKING_LABELS = {
    1: '1st',
    2: '2nd',
    3: '3rd',
}

# Pathogenicity labels
PATHOGENICITY_LABELS = {
    'pathogenic': 'P (病原性)',
    'likely_pathogenic': 'LP (病原性疑い)',
    'uncertain': 'VUS (意義不明)',
    'likely_benign': 'LB (良性疑い)',
    'benign': 'B (良性)',
}
