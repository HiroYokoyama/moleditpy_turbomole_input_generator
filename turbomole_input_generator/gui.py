"""PySide6 dialog for the TURBOMOLE Input Generator plugin.

Layout follows the non-Pro input generators' house style: titled
group boxes, a live preview that refreshes on every control change,
and a bold save button.  TURBOMOLE jobs are directories, so saving
picks a folder and writes the ``coord``/``control`` pair (see
design.md for this deliberate difference from the single-file
generators).
"""

import os

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
)

from . import PLUGIN_NAME, PLUGIN_VERSION
from .generator import (
    BASIS_SETS,
    FUNCTIONALS,
    TurbomoleSettings,
    generate,
    run_commands,
)

_JOB_LABELS = {
    "Single Point": "sp",
    "Geometry Optimisation (jobex)": "opt",
    "Frequencies (aoforce / NumForce)": "freq",
}

_DISPERSION_LABELS = {
    "None": "none",
    "D3, zero damping ($disp3)": "disp3",
    "D3, BJ damping ($disp3 -bj)": "disp3-bj",
    "D3, BJ + three-body ($disp3 bj abc)": "disp3-bj-abc",
    "D4 ($disp4)": "disp4",
}

_CORR_LABELS = {
    "None": "none",
    "RI-MP2": "mp2",
    "CC2": "cc2",
    "ADC(2)": "adc(2)",
    "CCS": "ccs",
    "CIS": "cis",
    "CIS(D)": "cis(d)",
}

_SCS_LABELS = {"None": "none", "SCS": "scs", "SOS": "sos"}

_FREEZE_LABELS = {
    "None": "none",
    "defcore (default frozen core)": "defcore",
    "implicit core count": "implicit",
}

_TDDFT_LABELS = {
    "None": "none",
    "RPA / full TDDFT ($scfinstab rpas)": "rpa",
    "TDA / CIS ($scfinstab ciss)": "tda",
}

_POP_LABELS = {
    "None": "none",
    "NPA ($pop npa)": "npa",
    "Wiberg ($pop wiberg)": "wiberg",
    "NPA + Wiberg": "both",
}

_POINTVAL_LABELS = {
    "None": "none",
    "Density, plt ($pointval)": "dens",
    "Density, Gaussian cube ($pointval fmt=cub)": "cube",
    "Electrostatic potential ($pointval pot)": "esp",
}


class TurbomoleInputDialog(QDialog):
    """Dialog that builds a TURBOMOLE job directory (coord + control)."""

    def __init__(self, parent=None, atoms=None, charge=0, multiplicity=1):
        super().__init__(parent)
        self.setWindowTitle(f"{PLUGIN_NAME} v{PLUGIN_VERSION}")
        self.resize(720, 820)
        self.setWindowFlags(
            self.windowFlags() | Qt.WindowType.WindowMinMaxButtonsHint
        )
        self.setSizeGripEnabled(True)
        self._atoms = atoms or []
        self._scf_choice = None  # method and dispersion before a ricc2 model
        self._build_ui(charge, multiplicity)
        self._update_preview()

    # ------------------------------------------------------------------
    def _build_ui(self, charge, multiplicity):
        layout = QVBoxLayout(self)

        calc_group = QGroupBox("Calculation Settings")
        calc_form = QFormLayout(calc_group)
        self.title_edit = QLineEdit()
        calc_form.addRow("Title:", self.title_edit)
        self.functional_combo = QComboBox()
        self.functional_combo.addItems(list(FUNCTIONALS))
        self.functional_combo.setCurrentText("B3LYP")
        calc_form.addRow("Method:", self.functional_combo)
        self.basis_combo = QComboBox()
        self.basis_combo.addItems(BASIS_SETS)
        calc_form.addRow("Basis set:", self.basis_combo)
        self.job_combo = QComboBox()
        self.job_combo.addItems(list(_JOB_LABELS))
        calc_form.addRow("Job type:", self.job_combo)
        layout.addWidget(calc_group)

        mol_group = QGroupBox("Molecular State")
        mol_layout = QHBoxLayout(mol_group)
        self.charge_spin = QSpinBox()
        self.charge_spin.setRange(-10, 10)
        self.charge_spin.setValue(charge)
        self.mult_spin = QSpinBox()
        self.mult_spin.setRange(1, 10)
        self.mult_spin.setValue(multiplicity)
        mol_layout.addWidget(QLabel("Charge:"))
        mol_layout.addWidget(self.charge_spin)
        mol_layout.addWidget(QLabel("Multiplicity:"))
        mol_layout.addWidget(self.mult_spin)
        mol_layout.addStretch(1)
        layout.addWidget(mol_group)

        scf_group = QGroupBox("SCF / RI")
        scf_form = QFormLayout(scf_group)
        self.ri_check = QCheckBox("RI approximation ($rij, run with ridft/jobex -ri)")
        scf_form.addRow("", self.ri_check)
        self.ricore_spin = QSpinBox()
        self.ricore_spin.setRange(0, 100000)
        self.ricore_spin.setValue(500)
        self.ricore_spin.setSuffix(" MB")
        scf_form.addRow("$ricore:", self.ricore_spin)
        self.scfconv_spin = QSpinBox()
        self.scfconv_spin.setRange(1, 10)
        self.scfconv_spin.setValue(7)
        scf_form.addRow("$scfconv:", self.scfconv_spin)
        self.marij_check = QCheckBox("MARI-J ($marij, needs RI)")
        scf_form.addRow("", self.marij_check)
        self.scfdamp_check = QCheckBox("SCF damping ($scfdamp, difficult cases)")
        scf_form.addRow("", self.scfdamp_check)
        self.uhf_check = QCheckBox("Unrestricted SCF ($uhf)")
        scf_form.addRow("", self.uhf_check)
        self.closed_shells_check = QCheckBox(
            "Explicit $closed shells occupation (C1)"
        )
        scf_form.addRow("", self.closed_shells_check)
        self.dispersion_combo = QComboBox()
        self.dispersion_combo.addItems(list(_DISPERSION_LABELS))
        scf_form.addRow("Dispersion:", self.dispersion_combo)
        layout.addWidget(scf_group)

        corr_group = QGroupBox("Correlated / Excited States (ricc2, escf)")
        corr_form = QFormLayout(corr_group)
        self.corr_combo = QComboBox()
        self.corr_combo.addItems(list(_CORR_LABELS))
        self.corr_combo.setToolTip(
            "ricc2 needs a Hartree-Fock reference: Method is set to HF, "
            "without dispersion."
        )
        corr_form.addRow("ricc2 model:", self.corr_combo)
        self.scs_combo = QComboBox()
        self.scs_combo.addItems(list(_SCS_LABELS))
        corr_form.addRow("Spin scaling (MP2):", self.scs_combo)
        self.freeze_combo = QComboBox()
        self.freeze_combo.addItems(list(_FREEZE_LABELS))
        corr_form.addRow("$freeze:", self.freeze_combo)
        self.freeze_core_spin = QSpinBox()
        self.freeze_core_spin.setRange(0, 1000)
        corr_form.addRow("Frozen core orbitals:", self.freeze_core_spin)
        self.maxcor_spin = QSpinBox()
        self.maxcor_spin.setRange(0, 1000000)
        self.maxcor_spin.setSuffix(" MB")
        self.maxcor_spin.setSpecialValueText("off")
        corr_form.addRow("$maxcor (0 = off):", self.maxcor_spin)
        self.exc_states_spin = QSpinBox()
        self.exc_states_spin.setRange(0, 100)
        corr_form.addRow("ricc2 excited states ($excitations):", self.exc_states_spin)
        self.exc_triplet_check = QCheckBox("ricc2 excitations as triplets")
        corr_form.addRow("", self.exc_triplet_check)
        self.tddft_combo = QComboBox()
        self.tddft_combo.addItems(list(_TDDFT_LABELS))
        corr_form.addRow("TDDFT (escf):", self.tddft_combo)
        self.tddft_nstates_spin = QSpinBox()
        self.tddft_nstates_spin.setRange(1, 100)
        self.tddft_nstates_spin.setValue(5)
        corr_form.addRow("$soes states (all irreps):", self.tddft_nstates_spin)
        self.tddft_triplet_check = QCheckBox("TDDFT triplets (rpat/cist)")
        corr_form.addRow("", self.tddft_triplet_check)
        layout.addWidget(corr_group)

        solv_group = QGroupBox("Solvent / Properties")
        solv_form = QFormLayout(solv_group)
        self.cosmo_check = QCheckBox("COSMO solvent model ($cosmo)")
        solv_form.addRow("", self.cosmo_check)
        self.cosmo_epsilon_edit = QLineEdit()
        self.cosmo_epsilon_edit.setPlaceholderText("epsilon (blank = infinity)")
        solv_form.addRow("COSMO epsilon:", self.cosmo_epsilon_edit)
        self.cosmo_solvent_edit = QLineEdit()
        self.cosmo_solvent_edit.setPlaceholderText("solvent name (optional)")
        solv_form.addRow("COSMO solvent:", self.cosmo_solvent_edit)
        self.cosmo_out_check = QCheckBox(
            "COSMO-RS file ($cosmo_out file=result.cosmo)"
        )
        solv_form.addRow("", self.cosmo_out_check)
        self.pop_combo = QComboBox()
        self.pop_combo.addItems(list(_POP_LABELS))
        solv_form.addRow("Population analysis:", self.pop_combo)
        self.pointval_combo = QComboBox()
        self.pointval_combo.addItems(list(_POINTVAL_LABELS))
        solv_form.addRow("Grid output:", self.pointval_combo)
        layout.addWidget(solv_group)

        preview_group = QGroupBox("Preview")
        preview_layout = QVBoxLayout(preview_group)
        self.preview_tabs = QTabWidget()
        self.control_preview = QPlainTextEdit()
        self.control_preview.setReadOnly(True)
        self.coord_preview = QPlainTextEdit()
        self.coord_preview.setReadOnly(True)
        self.preview_tabs.addTab(self.control_preview, "control")
        self.preview_tabs.addTab(self.coord_preview, "coord")
        preview_layout.addWidget(self.preview_tabs, 1)
        btn_refresh = QPushButton("Reset/Refresh Preview")
        btn_refresh.clicked.connect(self._update_preview)
        preview_layout.addWidget(btn_refresh)
        layout.addWidget(preview_group, 1)

        self.run_label = QLabel()
        layout.addWidget(self.run_label)

        buttons = QHBoxLayout()
        self.btn_save = QPushButton("Save Job Directory...")
        self.btn_save.setStyleSheet("font-weight: bold; padding: 5px;")
        self.btn_save.clicked.connect(self._save)
        buttons.addWidget(self.btn_save)
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.reject)
        buttons.addWidget(btn_close)
        layout.addLayout(buttons)

        self.corr_combo.currentIndexChanged.connect(self._corr_changed)
        self.mult_spin.valueChanged.connect(self._reference_changed)
        self.uhf_check.stateChanged.connect(self._reference_changed)
        self._reference_changed()

        # Live preview: every control refreshes it, like the other
        # non-Pro generators.
        for widget in self._all_controls():
            if isinstance(widget, QComboBox):
                widget.currentIndexChanged.connect(self._update_preview)
            elif isinstance(widget, QCheckBox):
                widget.stateChanged.connect(self._update_preview)
            elif isinstance(widget, QSpinBox):
                widget.valueChanged.connect(self._update_preview)
            elif isinstance(widget, QLineEdit):
                widget.textChanged.connect(self._update_preview)

    def _corr_changed(self):
        """Show the Hartree-Fock reference that a ricc2 model is run on."""
        correlated = _CORR_LABELS[self.corr_combo.currentText()] != "none"
        combos = (self.functional_combo, self.dispersion_combo)
        if correlated and self._scf_choice is None:
            self._scf_choice = [combo.currentText() for combo in combos]
            texts = ["HF", "None"]
        elif not correlated and self._scf_choice is not None:
            texts, self._scf_choice = self._scf_choice, None
        else:
            return
        for combo, text in zip(combos, texts):
            combo.setCurrentText(text)
            combo.setEnabled(not correlated)

    def _reference_changed(self):
        """Offer TDDFT triplets for a closed-shell reference only."""
        closed = self.mult_spin.value() == 1 and not self.uhf_check.isChecked()
        self.tddft_triplet_check.setEnabled(closed)

    def _all_controls(self):
        return (
            self.title_edit,
            self.functional_combo,
            self.basis_combo,
            self.job_combo,
            self.charge_spin,
            self.mult_spin,
            self.ri_check,
            self.ricore_spin,
            self.scfconv_spin,
            self.marij_check,
            self.scfdamp_check,
            self.uhf_check,
            self.closed_shells_check,
            self.dispersion_combo,
            self.corr_combo,
            self.scs_combo,
            self.freeze_combo,
            self.freeze_core_spin,
            self.maxcor_spin,
            self.exc_states_spin,
            self.exc_triplet_check,
            self.tddft_combo,
            self.tddft_nstates_spin,
            self.tddft_triplet_check,
            self.cosmo_check,
            self.cosmo_epsilon_edit,
            self.cosmo_solvent_edit,
            self.cosmo_out_check,
            self.pop_combo,
            self.pointval_combo,
        )

    # ------------------------------------------------------------------
    def settings(self) -> TurbomoleSettings:
        epsilon_text = self.cosmo_epsilon_edit.text().strip()
        maxcor = self.maxcor_spin.value()
        return TurbomoleSettings(
            title=self.title_edit.text().strip(),
            functional=self.functional_combo.currentText(),
            basis=self.basis_combo.currentText(),
            job=_JOB_LABELS[self.job_combo.currentText()],
            charge=self.charge_spin.value(),
            multiplicity=self.mult_spin.value(),
            ri=self.ri_check.isChecked(),
            ricore=self.ricore_spin.value(),
            scfconv=self.scfconv_spin.value(),
            marij=self.marij_check.isChecked(),
            scfdamp=self.scfdamp_check.isChecked(),
            uhf=self.uhf_check.isChecked(),
            closed_shells=self.closed_shells_check.isChecked(),
            dispersion=_DISPERSION_LABELS[self.dispersion_combo.currentText()],
            corr=_CORR_LABELS[self.corr_combo.currentText()],
            scs=_SCS_LABELS[self.scs_combo.currentText()],
            freeze=_FREEZE_LABELS[self.freeze_combo.currentText()],
            freeze_core=self.freeze_core_spin.value(),
            maxcor=maxcor if maxcor > 0 else None,
            exc_states=self.exc_states_spin.value(),
            exc_triplet=self.exc_triplet_check.isChecked(),
            tddft=_TDDFT_LABELS[self.tddft_combo.currentText()],
            tddft_triplet=self.tddft_triplet_check.isEnabled()
            and self.tddft_triplet_check.isChecked(),
            tddft_nstates=self.tddft_nstates_spin.value(),
            cosmo=self.cosmo_check.isChecked(),
            cosmo_epsilon=float(epsilon_text) if epsilon_text else None,
            cosmo_solvent=self.cosmo_solvent_edit.text().strip() or None,
            cosmo_out=self.cosmo_out_check.isChecked(),
            pop=_POP_LABELS[self.pop_combo.currentText()],
            pointval=_POINTVAL_LABELS[self.pointval_combo.currentText()],
        )

    def _update_preview(self):
        try:
            settings = self.settings()
            if self._atoms:
                files = generate(self._atoms, settings)
                self.control_preview.setPlainText(files["control"])
                self.coord_preview.setPlainText(files["coord"])
            else:
                self.control_preview.setPlainText(
                    "(no molecule loaded — preview unavailable)"
                )
                self.coord_preview.setPlainText("")
            cmds = "\n".join(run_commands(settings))
            self.run_label.setText(f"Run with:\n{cmds}")
        except (ValueError, TypeError) as exc:
            self.control_preview.setPlainText(f"Error: {exc}")
            # Nothing of the previous settings may stay on screen.
            self.coord_preview.clear()
            self.run_label.clear()

    def _save(self):
        if not self._atoms:
            QMessageBox.warning(self, "No Molecule", "No molecule is loaded.")
            return
        directory = QFileDialog.getExistingDirectory(
            self, "Choose an (empty) directory for the TURBOMOLE job"
        )
        if not directory:
            return
        try:
            files = generate(self._atoms, self.settings())
        except ValueError as exc:
            QMessageBox.critical(self, "Invalid Settings", str(exc))
            return
        existing = [
            name for name in files if os.path.exists(os.path.join(directory, name))
        ]
        if existing and QMessageBox.question(
            self,
            PLUGIN_NAME,
            f"This folder already has {' and '.join(existing)}. They may hold "
            "results of an earlier job, such as an optimised geometry. "
            "Replace them?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
            QMessageBox.StandardButton.No,
        ) != QMessageBox.StandardButton.Yes:
            return
        for name, text in files.items():
            with open(
                os.path.join(directory, name), "w", encoding="utf-8", newline="\n"
            ) as fh:
                fh.write(text)
        QMessageBox.information(
            self,
            "Saved",
            "Wrote coord and control to:\n" + directory,
        )
