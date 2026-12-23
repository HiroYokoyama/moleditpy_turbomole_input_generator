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


def test_tddft_triplet_box_is_for_closed_shells(dialog):
    dialog.tddft_combo.setCurrentIndex(1)
    dialog.tddft_triplet_check.setChecked(True)
    assert "$scfinstab rpat" in dialog.control_preview.toPlainText()
    dialog.mult_spin.setValue(3)
    assert not dialog.tddft_triplet_check.isEnabled()
    assert "$scfinstab urpa" in dialog.control_preview.toPlainText()


def test_refused_settings_clear_both_previews(dialog):
    assert dialog.coord_preview.toPlainText()
    dialog.charge_spin.setValue(1)
    assert "is not possible with 9 electrons" in dialog.control_preview.toPlainText()
    assert dialog.coord_preview.toPlainText() == ""


@pytest.mark.parametrize("existing", ["control", "coord"])
def test_used_job_folder_is_not_overwritten_unasked(
    dialog, monkeypatch, tmp_path, existing
):
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    buttons = QMessageBox.StandardButton
    answers, defaults = [buttons.No, buttons.Yes], []

    def question(parent, title, text, choices, default):
        assert existing in text
        defaults.append(default)
        return answers.pop(0)

    monkeypatch.setattr(
        QFileDialog, "getExistingDirectory", lambda *args: str(tmp_path)
    )
    monkeypatch.setattr(QMessageBox, "question", question)
    monkeypatch.setattr(QMessageBox, "information", lambda *args: None)
    (tmp_path / existing).write_text("result", encoding="utf-8")

    dialog._save()
    assert [path.name for path in tmp_path.iterdir()] == [existing]
    assert (tmp_path / existing).read_text(encoding="utf-8") == "result"
    dialog._save()
    assert (tmp_path / "control").read_bytes().endswith(b"$end\n")
    assert (tmp_path / "coord").read_bytes().startswith(b"$coord\n")
    assert defaults == [buttons.No, buttons.No]
