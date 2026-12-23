"""The real dialog; skipped where PySide6 is not installed."""

import pytest

pytest.importorskip("PySide6.QtWidgets")

from PySide6.QtWidgets import QApplication

from turbomole_input_generator.gui import TurbomoleInputDialog

WATER = [
    {"element": "O", "x": 0.0, "y": 0.0, "z": 0.0},
    {"element": "H", "x": 0.76, "y": 0.59, "z": 0.0},
    {"element": "H", "x": -0.76, "y": 0.59, "z": 0.0},
]


@pytest.fixture
def dialog():
    app = QApplication.instance() or QApplication([])
    dlg = TurbomoleInputDialog(atoms=WATER)
    yield dlg
    dlg.deleteLater()
    app.processEvents()


def test_ricc2_model_shows_hf_and_gives_the_method_back(dialog):
    dialog.functional_combo.setCurrentText("PBE0")
    dialog.dispersion_combo.setCurrentIndex(2)
    chosen = dialog.dispersion_combo.currentText()

    for model in ("RI-MP2", "CC2"):
        dialog.corr_combo.setCurrentText(model)
        assert dialog.functional_combo.currentText() == "HF"
        assert not dialog.functional_combo.isEnabled()
        assert dialog.dispersion_combo.currentText() == "None"
        assert not dialog.dispersion_combo.isEnabled()
        control = dialog.control_preview.toPlainText()
        assert "$ricc2" in control
        assert "$dft" not in control

    dialog.corr_combo.setCurrentText("None")
    assert dialog.functional_combo.currentText() == "PBE0"
    assert dialog.functional_combo.isEnabled()
    assert dialog.dispersion_combo.currentText() == chosen
    assert dialog.dispersion_combo.isEnabled()
    assert "functional PBE0" in dialog.control_preview.toPlainText()


def test_optimisation_command_follows_the_ricc2_model(dialog):
    dialog.job_combo.setCurrentIndex(1)
    assert dialog.run_label.text() == "Run with:\njobex > jobex.out"
    dialog.corr_combo.setCurrentText("RI-MP2")
    assert dialog.run_label.text() == "Run with:\njobex -level cc2 > jobex.out"
    # Refused: the command of the previous choice must not stay on screen.
    dialog.corr_combo.setCurrentText("ADC(2)")
    assert "RI-MP2 and CC2 only" in dialog.control_preview.toPlainText()
    assert dialog.run_label.text() == ""
