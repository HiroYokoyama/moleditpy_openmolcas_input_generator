"""PySide6 dialog for the OpenMolcas Input Generator plugin.

Layout and conventions follow the other non-Pro repo generators
(VASP / CP2K / Quantum ESPRESSO): the dialog is constructed with
keyword arguments (persistent_settings, get_molecule, mark_modified,
context), exposes read_settings()/apply_settings() dicts, and keeps
the shared persistent-settings dict in sync on every preview refresh.
"""

import logging

logger = logging.getLogger(__name__)

from PySide6.QtCore import QEvent, Qt
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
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
    QVBoxLayout,
)

from . import PLUGIN_NAME, PLUGIN_VERSION
from .writer import (
    BASIS_SETS,
    FUNCTIONALS,
    SOLVENTS,
    MolcasSettings,
    default_settings,
    generate_input,
    is_ghost_label,
    parse_xyz,
)

_JOB_LABELS = {
    "Single Point": "SP",
    "Geometry Optimization": "OPT",
    "Frequencies": "FREQ",
}
_JOB_CODES = {code: label for label, code in _JOB_LABELS.items()}
_TS_LABELS = {
    "Minimum (no TS search)": "",
    "TS (mode following)": "TS",
}
_TS_CODES = {code: label for label, code in _TS_LABELS.items()}


def atom_symbol(atom):
    """Element of an RDKit atom, or its label when it is a ghost atom."""
    if atom.HasProp("custom_symbol"):
        label = atom.GetProp("custom_symbol").strip()
        if is_ghost_label(label):
            return label
    return atom.GetSymbol()


def mol_to_xyz(mol):
    """XYZ text + formal charge for an RDKit molecule (or ("", 0))."""
    if mol is None:
        return "", 0
    try:
        conf = mol.GetConformer()
        lines = [str(mol.GetNumAtoms()), ""]
        for atom in mol.GetAtoms():
            pos = conf.GetAtomPosition(atom.GetIdx())
            lines.append(f"{atom_symbol(atom)} {pos.x:.6f} {pos.y:.6f} {pos.z:.6f}")
    except Exception:  # noqa: BLE001
        return "", 0
    charge = 0
    try:
        from rdkit import Chem

        charge = Chem.GetFormalCharge(mol)
    except Exception:  # noqa: BLE001, S110
        pass
    return "\n".join(lines), charge


def charge_and_multiplicity(mol):
    """(charge, multiplicity) of an RDKit molecule, or None if unreadable.

    The multiplicity comes from the radical electrons; the electron count
    settles what they leave open.
    """
    try:
        charge = electrons = unpaired = 0
        for atom in mol.GetAtoms():
            if is_ghost_label(atom_symbol(atom)):
                continue  # neither nucleus nor electrons
            charge += atom.GetFormalCharge()
            electrons += atom.GetAtomicNum()
            unpaired += atom.GetNumRadicalElectrons()
        electrons -= charge
        if (electrons - unpaired) % 2:
            unpaired = unpaired - 1 if unpaired else 1
        return int(charge), int(unpaired) + 1
    except Exception:  # noqa: BLE001
        return None


def charge_signature(mol):
    """What the charge and multiplicity depend on; None if unreadable.

    Lists, not tuples, so that it compares equal after a project was
    saved and loaded.
    """
    try:
        return [
            [
                0 if is_ghost_label(atom_symbol(atom)) else int(atom.GetAtomicNum()),
                int(atom.GetFormalCharge()),
                int(atom.GetNumRadicalElectrons()),
            ]
            for atom in mol.GetAtoms()
        ]
    except Exception:  # noqa: BLE001
        return None


def molecule_xyz_from_context(context):
    """Best-effort XYZ text + charge for the molecule in the editor."""
    mol = None
    try:
        mol = context.current_molecule
    except Exception:  # noqa: BLE001
        mol = None
    return mol_to_xyz(mol)


class OpenMolcasInputDialog(QDialog):
    """Dialog that builds an OpenMolcas .input file from dialog state."""

    def __init__(
        self,
        parent=None,
        persistent_settings=None,
        get_molecule=None,
        mark_modified=None,
        context=None,
    ):
        super().__init__(parent)
        self.setWindowTitle(f"{PLUGIN_NAME} v{PLUGIN_VERSION}")
        self.resize(940, 720)
        self.setWindowFlags(
            self.windowFlags() | Qt.WindowType.WindowMinMaxButtonsHint
        )
        self.setSizeGripEnabled(True)
        self._context = context
        self._get_molecule = get_molecule
        self._mark_modified = mark_modified
        self.persistent_settings = (
            persistent_settings if persistent_settings is not None else {}
        )

        root = QHBoxLayout(self)
        left = QVBoxLayout()
        right = QVBoxLayout()
        root.addLayout(left, 1)
        root.addLayout(right, 1)

        form = QFormLayout()
        self.title_edit = QLineEdit("OpenMolcas calculation")
        form.addRow("Title", self.title_edit)

        self.method_combo = QComboBox()
        self.method_combo.addItems(["HF", "DFT", "MP2", "RASSCF"])
        form.addRow("Method", self.method_combo)

        self.functional_combo = QComboBox()
        self.functional_combo.setEditable(True)
        self.functional_combo.addItems(FUNCTIONALS)
        form.addRow("Functional (DFT)", self.functional_combo)

        self.basis_combo = QComboBox()
        self.basis_combo.setEditable(True)
        self.basis_combo.addItems(BASIS_SETS)
        form.addRow("Basis set", self.basis_combo)

        self.job_combo = QComboBox()
        self.job_combo.addItems(list(_JOB_LABELS))
        form.addRow("Job", self.job_combo)

        self.ts_combo = QComboBox()
        self.ts_combo.addItems(list(_TS_LABELS))
        form.addRow("TS search (OPT)", self.ts_combo)

        self.charge_spin = QSpinBox()
        self.charge_spin.setRange(-10, 10)
        form.addRow("Charge", self.charge_spin)

        self.mult_spin = QSpinBox()
        self.mult_spin.setRange(1, 10)
        self.mult_spin.setValue(1)
        form.addRow("Multiplicity", self.mult_spin)

        self.uhf_check = QCheckBox("UHF (open shell)")
        form.addRow("", self.uhf_check)

        self.ricd_check = QCheckBox("RICD (Cholesky / RI integrals)")
        form.addRow("", self.ricd_check)

        self.cd_spin = QDoubleSpinBox()
        self.cd_spin.setRange(0.0, 0.1)
        self.cd_spin.setDecimals(7)
        self.cd_spin.setSingleStep(0.00001)
        self.cd_spin.setSpecialValueText("default (1.0E-4)")
        form.addRow("CD threshold", self.cd_spin)

        self.solvent_combo = QComboBox()
        self.solvent_combo.addItem("None (gas phase)", "")
        for name in SOLVENTS:
            self.solvent_combo.addItem(name, name)
        form.addRow("PCM solvent", self.solvent_combo)

        self.mp2_freeze_spin = QSpinBox()
        self.mp2_freeze_spin.setRange(0, 500)
        self.mp2_freeze_spin.setSpecialValueText("automatic (core frozen)")
        form.addRow("MP2 frozen orbitals (FREEze)", self.mp2_freeze_spin)
        self.mp2_all_electron_check = QCheckBox("MP2: correlate all electrons")
        self.mp2_all_electron_check.toggled.connect(self.mp2_freeze_spin.setDisabled)
        form.addRow("", self.mp2_all_electron_check)
        left.addLayout(form)

        rasscf_box = QGroupBox("RASSCF active space")
        rasscf_form = QFormLayout(rasscf_box)
        self.nactel_spin = QSpinBox()
        self.nactel_spin.setRange(0, 100)
        rasscf_form.addRow("Active electrons (nActEl)", self.nactel_spin)
        self.ras2_spin = QSpinBox()
        self.ras2_spin.setRange(0, 100)
        rasscf_form.addRow("RAS2 orbitals", self.ras2_spin)
        self.ciroots_spin = QSpinBox()
        self.ciroots_spin.setRange(1, 20)
        self.ciroots_spin.setValue(1)
        rasscf_form.addRow("CI roots", self.ciroots_spin)
        self.relaxroot_spin = QSpinBox()
        self.relaxroot_spin.setRange(1, 20)
        self.relaxroot_spin.setToolTip(
            "With more than one CI root: the state that an optimization or "
            "frequency job follows (1 = lowest)"
        )
        rasscf_form.addRow("Root to optimize", self.relaxroot_spin)
        self.inactive_spin = QSpinBox()
        self.inactive_spin.setRange(0, 500)
        self.inactive_spin.setSpecialValueText("automatic")
        rasscf_form.addRow("Inactive orbitals", self.inactive_spin)
        self.ras1_spin = QSpinBox()
        self.ras1_spin.setRange(0, 100)
        rasscf_form.addRow("RAS1 orbitals", self.ras1_spin)
        self.ras3_spin = QSpinBox()
        self.ras3_spin.setRange(0, 100)
        rasscf_form.addRow("RAS3 orbitals", self.ras3_spin)
        self.ras1_holes_spin = QSpinBox()
        self.ras1_holes_spin.setRange(0, 100)
        rasscf_form.addRow("Max holes in RAS1", self.ras1_holes_spin)
        self.ras3_el_spin = QSpinBox()
        self.ras3_el_spin.setRange(0, 100)
        rasscf_form.addRow("Max electrons in RAS3", self.ras3_el_spin)
        self.rassi_check = QCheckBox("Spin-orbit RASSI (single point)")
        rasscf_form.addRow("", self.rassi_check)
        left.addWidget(rasscf_box)

        caspt2_box = QGroupBox("CASPT2 (after RASSCF)")
        caspt2_form = QFormLayout(caspt2_box)
        self.caspt2_check = QCheckBox("Run CASPT2")
        caspt2_form.addRow("", self.caspt2_check)
        self.ipea_spin = QDoubleSpinBox()
        self.ipea_spin.setRange(0.0, 1.0)
        self.ipea_spin.setDecimals(2)
        self.ipea_spin.setSingleStep(0.05)
        self.ipea_spin.setValue(0.25)
        caspt2_form.addRow("IPEA shift", self.ipea_spin)
        self.imag_spin = QDoubleSpinBox()
        self.imag_spin.setRange(0.0, 1.0)
        self.imag_spin.setDecimals(2)
        self.imag_spin.setSingleStep(0.05)
        caspt2_form.addRow("Imaginary shift", self.imag_spin)
        self.multistate_check = QCheckBox("MS-CASPT2 over all CI roots")
        caspt2_form.addRow("", self.multistate_check)
        left.addWidget(caspt2_box)
        left.addStretch(1)

        right.addWidget(QGroupBox("Coordinates (XYZ)"))
        self.xyz_edit = QPlainTextEdit()
        self.xyz_edit.setPlaceholderText("3\n\nO 0.0 0.0 0.0\nH ...")
        right.addWidget(self.xyz_edit, 1)
        self.molecule_note = QLabel("")
        self.molecule_note.setWordWrap(True)
        self.molecule_note.setStyleSheet("color: #b35900;")
        self.molecule_note.hide()
        right.addWidget(self.molecule_note)
        self.reload_button = QPushButton("Reload from editor")
        self.reload_button.clicked.connect(self.reload_molecule)
        right.addWidget(self.reload_button)

        mol = self._current_molecule()
        xyz, _ = mol_to_xyz(mol)
        if xyz:
            self.xyz_edit.setPlainText(xyz)
        self._loaded_state = (xyz, charge_signature(mol))
        self._molecule_xyz = self.xyz_edit.toPlainText()
        self._charge_signature = None
        self._new_project = False

        right.addWidget(QGroupBox("Preview (.input)"))
        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        right.addWidget(self.preview, 1)

        buttons = QHBoxLayout()
        self.save_button = QPushButton("Save .input…")
        self.save_button.clicked.connect(self._save)
        buttons.addWidget(self.save_button)
        copy_button = QPushButton("Copy")
        copy_button.clicked.connect(self._copy_preview)
        buttons.addWidget(copy_button)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.reject)
        buttons.addWidget(close_button)
        right.addLayout(buttons)

        if self.persistent_settings:
            self.apply_settings(self.persistent_settings)
        self._take_charge(mol if xyz else None)

        watched = (
            self.title_edit,
            self.method_combo,
            self.functional_combo,
            self.basis_combo,
            self.job_combo,
            self.ts_combo,
            self.solvent_combo,
            self.charge_spin,
            self.mult_spin,
            self.cd_spin,
            self.ipea_spin,
            self.imag_spin,
            self.mp2_freeze_spin,
            self.mp2_all_electron_check,
            self.nactel_spin,
            self.ras2_spin,
            self.ciroots_spin,
            self.relaxroot_spin,
            self.inactive_spin,
            self.ras1_spin,
            self.ras3_spin,
            self.ras1_holes_spin,
            self.ras3_el_spin,
            self.uhf_check,
            self.ricd_check,
            self.caspt2_check,
            self.multistate_check,
            self.rassi_check,
            self.xyz_edit,
        )
        for widget in watched:
            if isinstance(widget, QPlainTextEdit):
                widget.textChanged.connect(self._refresh_preview)
            elif isinstance(widget, QComboBox):
                widget.currentTextChanged.connect(self._refresh_preview)
            elif isinstance(widget, (QSpinBox, QDoubleSpinBox)):
                widget.valueChanged.connect(self._refresh_preview)
            elif isinstance(widget, QCheckBox):
                widget.toggled.connect(self._refresh_preview)
            else:
                widget.textChanged.connect(self._refresh_preview)
        self._refresh_preview()

    # -- molecule --

    def _current_molecule(self):
        """The molecule in the editor, or None."""
        mol = None
        if self._get_molecule is not None:
            try:
                mol = self._get_molecule()
            except Exception as exc:  # noqa: BLE001  # pragma: no cover - host API guard
                logger.warning("%s: could not read the molecule: %s", PLUGIN_NAME, exc)
        if mol is None and self._context is not None:
            try:
                mol = self._context.current_molecule
            except Exception:  # noqa: BLE001
                mol = None
        return mol

    def _take_charge(self, mol):
        """Set charge and multiplicity unless they were set for these atoms.

        The values in the dialog belong to the molecule they were last used
        for, and are kept for that one only.
        """
        signature = charge_signature(mol) if mol is not None else None
        if signature is not None and signature != self._charge_signature:
            derived = charge_and_multiplicity(mol)
            if derived is not None:
                self.charge_spin.setValue(derived[0])
                self.mult_spin.setValue(derived[1])
        self._charge_signature = signature

    def reload_molecule(self):
        """Replace the coordinates by those of the molecule in the editor."""
        mol = self._current_molecule()
        xyz, _ = mol_to_xyz(mol)
        self._loaded_state = (xyz, charge_signature(mol))
        self._new_project = False
        self._show_note("" if xyz else "MoleditPy has no 3D molecule now.")
        self.xyz_edit.setPlainText(xyz)
        self._molecule_xyz = self.xyz_edit.toPlainText()
        self._take_charge(mol if xyz else None)
        self._refresh_preview()

    def follow_molecule(self):
        """Take over the editor's molecule if it is not the one shown any more.

        Nothing tells the dialog about an edit in the main window, so this
        runs when the window becomes active, from the menu and before saving.
        """
        if self._get_molecule is None and self._context is None:
            return
        mol = self._current_molecule()
        state = (mol_to_xyz(mol)[0], charge_signature(mol))
        if self._new_project:
            self.reload_molecule()
        elif state == self._loaded_state:
            self._show_note("")
        elif not state[0]:
            self._show_note(
                "MoleditPy has no 3D molecule now. The coordinates above are the "
                "earlier ones."
            )
        elif self.xyz_edit.toPlainText() != self._molecule_xyz:
            self._show_note(
                "The molecule in MoleditPy has changed, but these coordinates were "
                "edited by hand and are kept. Reload from editor replaces them."
            )
        else:
            self.reload_molecule()

    def project_loaded(self, settings):
        """Show the settings of a project whose molecule is still to come."""
        self.apply_settings(settings)
        self._new_project = True

    def _show_note(self, text):
        self.molecule_note.setText(text)
        self.molecule_note.setVisible(bool(text))

    def event(self, event):
        """Coming back from the main window: show the molecule as it is now."""
        handled = super().event(event)
        if (
            event.type() == QEvent.Type.WindowActivate
            and hasattr(self, "_new_project")
            and self.isVisible()
        ):
            self.follow_molecule()
        return handled

    # -- settings dict (the sibling generators' read/apply pattern) --

    def read_settings(self):
        """Current dialog state as a plain dict (no coordinates)."""
        return {
            "title": self.title_edit.text().strip() or "OpenMolcas calculation",
            "method": self.method_combo.currentText(),
            "functional": self.functional_combo.currentText().strip(),
            "basis": self.basis_combo.currentText().strip(),
            "job": _JOB_LABELS[self.job_combo.currentText()],
            "charge": self.charge_spin.value(),
            "multiplicity": self.mult_spin.value(),
            "uhf": self.uhf_check.isChecked(),
            "ricd": self.ricd_check.isChecked(),
            "cd_threshold": self.cd_spin.value(),
            "solvent": self.solvent_combo.currentData() or "",
            "mp2_freeze": (
                0
                if self.mp2_all_electron_check.isChecked()
                else self.mp2_freeze_spin.value()
            ),
            "mp2_all_electron": self.mp2_all_electron_check.isChecked(),
            "ts_keyword": _TS_LABELS[self.ts_combo.currentText()],
            "n_act_el": self.nactel_spin.value(),
            "ras2": self.ras2_spin.value(),
            "ci_roots": self.ciroots_spin.value(),
            "relax_root": self.relaxroot_spin.value(),
            "inactive": self.inactive_spin.value(),
            "ras1_orbs": self.ras1_spin.value(),
            "ras3_orbs": self.ras3_spin.value(),
            "ras1_holes": self.ras1_holes_spin.value(),
            "ras3_electrons": self.ras3_el_spin.value(),
            "caspt2": self.caspt2_check.isChecked(),
            "caspt2_ipea": self.ipea_spin.value(),
            "caspt2_imag": self.imag_spin.value(),
            "caspt2_multistate": self.multistate_check.isChecked(),
            "rassi_so": self.rassi_check.isChecked(),
        }

    def apply_settings(self, settings):
        """Apply a settings dict (merged over the writer defaults)."""
        merged = {**default_settings(), **(settings or {})}
        # The atoms that the charge and multiplicity below were set for.
        self._charge_signature = merged.get("charge_mult_atoms")
        self.title_edit.setText(merged["title"])
        self.method_combo.setCurrentText(merged["method"])
        self.functional_combo.setCurrentText(merged["functional"])
        self.basis_combo.setCurrentText(merged["basis"])
        self.job_combo.setCurrentText(_JOB_CODES.get(merged["job"], "Single Point"))
        # Projects of earlier versions can hold FindTS, which is no longer offered.
        ts_code = "TS" if merged["ts_keyword"] == "FindTS" else merged["ts_keyword"]
        self.ts_combo.setCurrentText(_TS_CODES.get(ts_code, _TS_CODES[""]))
        index = self.solvent_combo.findData(merged["solvent"])
        self.solvent_combo.setCurrentIndex(max(index, 0))
        self.charge_spin.setValue(merged["charge"])
        self.mult_spin.setValue(merged["multiplicity"])
        self.uhf_check.setChecked(merged["uhf"])
        self.ricd_check.setChecked(merged["ricd"])
        self.cd_spin.setValue(merged["cd_threshold"])
        self.mp2_freeze_spin.setValue(merged["mp2_freeze"])
        self.mp2_all_electron_check.setChecked(merged["mp2_all_electron"])
        self.nactel_spin.setValue(merged["n_act_el"])
        self.ras2_spin.setValue(merged["ras2"])
        self.ciroots_spin.setValue(merged["ci_roots"])
        self.relaxroot_spin.setValue(merged["relax_root"])
        self.inactive_spin.setValue(merged["inactive"])
        self.ras1_spin.setValue(merged["ras1_orbs"])
        self.ras3_spin.setValue(merged["ras3_orbs"])
        self.ras1_holes_spin.setValue(merged["ras1_holes"])
        self.ras3_el_spin.setValue(merged["ras3_electrons"])
        self.caspt2_check.setChecked(merged["caspt2"])
        self.ipea_spin.setValue(merged["caspt2_ipea"])
        self.imag_spin.setValue(merged["caspt2_imag"])
        self.multistate_check.setChecked(merged["caspt2_multistate"])
        self.rassi_check.setChecked(merged["rassi_so"])
        self._refresh_preview()

    def build_settings(self):
        """Build MolcasSettings from the current dialog state."""
        xyz = self.xyz_edit.toPlainText().strip()
        atoms = parse_xyz(xyz) if xyz else []
        values = self.read_settings()
        return MolcasSettings(atoms=atoms, **values)

    def _refresh_preview(self):
        try:
            text = generate_input(self.build_settings())
        except Exception as exc:  # noqa: BLE001  # show the problem instead of stale text
            text = f"* {exc}"
        self.preview.setPlainText(text)
        try:
            self.persistent_settings.update(self.read_settings())
            # Which atoms the charge and multiplicity were set for. Not
            # known when the coordinates were edited by hand.
            if (
                self._charge_signature is not None
                and self.xyz_edit.toPlainText() == self._molecule_xyz
            ):
                self.persistent_settings["charge_mult_atoms"] = self._charge_signature
            else:
                self.persistent_settings.pop("charge_mult_atoms", None)
        except Exception:  # noqa: BLE001, S110
            pass

    def _copy_preview(self):
        QApplication.clipboard().setText(self.preview.toPlainText())

    def _save(self):
        self.follow_molecule()
        try:
            text = generate_input(self.build_settings())
        except Exception as exc:  # noqa: BLE001
            QMessageBox.warning(self, "Cannot generate input", str(exc))
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Save OpenMolcas input", "molcas.input", "Molcas input (*.input)"
        )
        if path:
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(text)
            if self._mark_modified is not None:
                try:
                    self._mark_modified()
                except Exception:  # noqa: BLE001, S110  # pragma: no cover - host API guard
                    pass
