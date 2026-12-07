#!/usr/bin/env python3
"""
WCAG 2.2 AA Accessibility Tests
================================
Tests for contrast ratios, accessible names, keyboard navigation,
focus visibility, and color-independent information.
"""

import os
import sys
import unittest

# Path setup
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'gui'))

# Set offscreen platform before importing Qt
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')


class TestContrastRatios(unittest.TestCase):
    """Test WCAG 2.x contrast ratio calculations."""

    def setUp(self):
        from gui.core.accessibility import wcag_contrast_ratio, meets_aa_normal, meets_aa_large
        self.contrast = wcag_contrast_ratio
        self.meets_aa = meets_aa_normal
        self.meets_aa_large = meets_aa_large

    def test_black_on_white_is_21(self):
        ratio = self.contrast('#000000', '#ffffff')
        self.assertAlmostEqual(ratio, 21.0, places=0)

    def test_white_on_white_is_1(self):
        ratio = self.contrast('#ffffff', '#ffffff')
        self.assertAlmostEqual(ratio, 1.0, places=1)

    def test_old_gray_fails_aa(self):
        """#7f8c8d on white does NOT meet WCAG AA (4.5:1)."""
        self.assertFalse(self.meets_aa('#7f8c8d', '#ffffff'))

    def test_new_gray_passes_aa(self):
        """#595959 on white DOES meet WCAG AA."""
        self.assertTrue(self.meets_aa('#595959', '#ffffff'))

    def test_old_light_gray_fails_aa(self):
        """#999999 on white does NOT meet WCAG AA."""
        self.assertFalse(self.meets_aa('#999999', '#ffffff'))

    def test_new_light_gray_passes_aa(self):
        """#767676 on white DOES meet WCAG AA."""
        self.assertTrue(self.meets_aa('#767676', '#ffffff'))

    def test_white_on_dark_passes_aa(self):
        """White text on #2c3e50 dark background should pass AA."""
        self.assertTrue(self.meets_aa('#ffffff', '#2c3e50'))

    def test_green_button_text_passes_aa(self):
        """White text on #1a8535 green should pass AA for normal text."""
        self.assertTrue(self.meets_aa('#ffffff', '#1a8535'))


class TestEnsureAAContrast(unittest.TestCase):
    """Test automatic contrast adjustment."""

    def test_ensure_aa_darkens_light_color(self):
        from gui.core.accessibility import ensure_aa_contrast, meets_aa_normal
        adjusted = ensure_aa_contrast('#7f8c8d', '#ffffff')
        self.assertTrue(meets_aa_normal(adjusted, '#ffffff'))

    def test_ensure_aa_keeps_compliant_color(self):
        from gui.core.accessibility import ensure_aa_contrast
        original = '#333333'
        adjusted = ensure_aa_contrast(original, '#ffffff')
        self.assertEqual(adjusted, original)


class TestFixKnownColors(unittest.TestCase):
    """Test known color replacement mapping."""

    def test_fix_gray(self):
        from gui.core.accessibility import fix_known_colors
        self.assertEqual(fix_known_colors('#7f8c8d'), '#595959')

    def test_fix_light_gray(self):
        from gui.core.accessibility import fix_known_colors
        self.assertEqual(fix_known_colors('#999999'), '#767676')

    def test_unknown_color_unchanged(self):
        from gui.core.accessibility import fix_known_colors
        self.assertEqual(fix_known_colors('#3498db'), '#3498db')


class TestAccessibleNameExists(unittest.TestCase):
    """Test that key widgets have accessible names set."""

    def test_tool_card_has_accessible_name(self):
        from PyQt5.QtWidgets import QApplication
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.ngs_launcher import ToolCard
        card = ToolCard('Test Tool', '#3498db', 'test_tool')
        card.setup_ui('Test Tool', 'A test tool', '')
        self.assertTrue(len(card.accessibleName()) > 0)

    def test_bam_selector_buttons_have_names(self):
        from PyQt5.QtWidgets import QApplication
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.core.widgets import BAMFileSelector
        selector = BAMFileSelector()
        self.assertTrue(len(selector.add_btn.accessibleName()) > 0)
        self.assertTrue(len(selector.remove_btn.accessibleName()) > 0)

    def test_output_dir_browse_has_name(self):
        from PyQt5.QtWidgets import QApplication
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.core.widgets import OutputDirWidget
        widget = OutputDirWidget()
        self.assertTrue(len(widget.browse_btn.accessibleName()) > 0)


class TestKeyboardNavigation(unittest.TestCase):
    """Test keyboard accessibility."""

    def test_tool_card_has_strong_focus(self):
        from PyQt5.QtWidgets import QApplication
        from PyQt5.QtCore import Qt
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.ngs_launcher import ToolCard
        card = ToolCard('Test', '#3498db', 'test')
        card.setup_ui('Test', 'Description', '')
        self.assertEqual(card.focusPolicy(), Qt.StrongFocus)

    def test_preset_card_has_strong_focus(self):
        from PyQt5.QtWidgets import QApplication
        from PyQt5.QtCore import Qt
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.pipeline_settings_gui import PresetCard
        preset_data = {
            'name': 'Test',
            'description': 'Test preset',
            'icon': '',
            'color': '#3498db',
            'settings': {}
        }
        card = PresetCard('test', preset_data)
        self.assertEqual(card.focusPolicy(), Qt.StrongFocus)


class TestFocusVisibility(unittest.TestCase):
    """Test that styled buttons include :focus pseudo-state."""

    def test_log_save_button_has_focus_style(self):
        from PyQt5.QtWidgets import QApplication
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.core.widgets import LogWidget
        log_widget = LogWidget()
        stylesheet = log_widget.save_btn.styleSheet()
        self.assertIn(':focus', stylesheet)

    def test_log_clear_button_has_focus_style(self):
        from PyQt5.QtWidgets import QApplication
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.core.widgets import LogWidget
        log_widget = LogWidget()
        stylesheet = log_widget.clear_btn.styleSheet()
        self.assertIn(':focus', stylesheet)


class TestProgressAccessibility(unittest.TestCase):
    """Test ProgressWidget accessibility updates."""

    def test_progress_accessible_name_updates(self):
        from PyQt5.QtWidgets import QApplication
        app = QApplication.instance() or QApplication(sys.argv)

        from gui.core.widgets import ProgressWidget
        pw = ProgressWidget()
        pw.set_progress(50)
        self.assertIn('50', pw.progress_bar.accessibleName())


class TestColorIndependentInfo(unittest.TestCase):
    """Test that color is not the sole means of conveying information."""

    def test_relatedness_labels_exist(self):
        from gui.core.accessibility import RELATEDNESS_LABELS
        self.assertIn('pass', RELATEDNESS_LABELS)
        self.assertIn('high', RELATEDNESS_LABELS)
        self.assertIn('medium', RELATEDNESS_LABELS)
        self.assertIn('low', RELATEDNESS_LABELS)

    def test_ranking_labels_exist(self):
        from gui.core.accessibility import RANKING_LABELS
        self.assertIn(1, RANKING_LABELS)
        self.assertIn(2, RANKING_LABELS)
        self.assertIn(3, RANKING_LABELS)


class TestNextflowTabAccessibility(unittest.TestCase):
    """Nextflow設定タブのアクセシビリティテスト"""

    @classmethod
    def setUpClass(cls):
        try:
            from PyQt5.QtWidgets import QApplication
            cls.app = QApplication.instance() or QApplication(sys.argv)
            cls.has_qt = True
        except ImportError:
            cls.has_qt = False

    @unittest.skipUnless(
        os.environ.get('QT_QPA_PLATFORM') == 'offscreen',
        "GUI tests require offscreen platform"
    )
    def test_nextflow_radio_buttons_have_accessible_names(self):
        """Nextflowエンジン選択ラジオボタンにアクセシブル名がある"""
        if not self.has_qt:
            self.skipTest("PyQt5 not available")
        from pipeline_settings_gui import PipelineSettingsGUI
        gui = PipelineSettingsGUI()
        self.assertTrue(gui.engine_bash_radio.accessibleName())
        self.assertTrue(gui.engine_nf_radio.accessibleName())

    @unittest.skipUnless(
        os.environ.get('QT_QPA_PLATFORM') == 'offscreen',
        "GUI tests require offscreen platform"
    )
    def test_nextflow_profile_checkboxes_have_accessible_names(self):
        """Nextflowプロファイルチェックボックスにアクセシブル名がある"""
        if not self.has_qt:
            self.skipTest("PyQt5 not available")
        from pipeline_settings_gui import PipelineSettingsGUI
        gui = PipelineSettingsGUI()
        for cb in [gui.nf_profile_conda, gui.nf_profile_gpu, gui.nf_profile_local,
                   gui.nf_profile_docker, gui.nf_profile_singularity, gui.nf_profile_test]:
            self.assertTrue(cb.accessibleName(), f"Missing accessible name on {cb.text()}")

    @unittest.skipUnless(
        os.environ.get('QT_QPA_PLATFORM') == 'offscreen',
        "GUI tests require offscreen platform"
    )
    def test_nextflow_path_inputs_have_accessible_names(self):
        """Nextflowパス入力にアクセシブル名がある"""
        if not self.has_qt:
            self.skipTest("PyQt5 not available")
        from pipeline_settings_gui import PipelineSettingsGUI
        gui = PipelineSettingsGUI()
        self.assertTrue(gui.nf_binary_edit.accessibleName())
        self.assertTrue(gui.nf_main_nf_edit.accessibleName())
        self.assertTrue(gui.nf_work_dir_edit.accessibleName())

    @unittest.skipUnless(
        os.environ.get('QT_QPA_PLATFORM') == 'offscreen',
        "GUI tests require offscreen platform"
    )
    def test_nextflow_resource_spinboxes_have_accessible_names(self):
        """Nextflowリソーススピンボックスにアクセシブル名がある"""
        if not self.has_qt:
            self.skipTest("PyQt5 not available")
        from pipeline_settings_gui import PipelineSettingsGUI
        gui = PipelineSettingsGUI()
        self.assertTrue(gui.nf_max_cpus_spin.accessibleName())
        self.assertTrue(gui.nf_max_memory_spin.accessibleName())


class TestPathSanitization(unittest.TestCase):
    """パスサニタイズのセキュリティテスト"""

    def test_sanitize_removes_shell_metacharacters(self):
        """シェルメタ文字が除去される"""
        from pipeline_settings_gui import PipelineSettingsGUI
        self.assertNotIn(';', PipelineSettingsGUI._sanitize_path('/path;rm -rf /'))
        self.assertNotIn('|', PipelineSettingsGUI._sanitize_path('/path|cat /etc/passwd'))
        self.assertNotIn('`', PipelineSettingsGUI._sanitize_path('/path`whoami`'))
        self.assertNotIn('$', PipelineSettingsGUI._sanitize_path('/path$(id)'))

    def test_sanitize_normalizes_path(self):
        """パスが正規化される"""
        from pipeline_settings_gui import PipelineSettingsGUI
        result = PipelineSettingsGUI._sanitize_path('/home/user/../etc/passwd')
        self.assertNotIn('..', result)

    def test_sanitize_empty_string(self):
        """空文字列はそのまま返る"""
        from pipeline_settings_gui import PipelineSettingsGUI
        self.assertEqual(PipelineSettingsGUI._sanitize_path(''), '')

    def test_sanitize_normal_path(self):
        """正常なパスは維持される"""
        from pipeline_settings_gui import PipelineSettingsGUI
        result = PipelineSettingsGUI._sanitize_path('/home/user/NGS/nextflow/main.nf')
        self.assertEqual(result, '/home/user/NGS/nextflow/main.nf')


if __name__ == '__main__':
    unittest.main()
