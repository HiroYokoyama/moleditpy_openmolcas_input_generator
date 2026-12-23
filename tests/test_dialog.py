"""Offscreen smoke test for the dialog (skipped without PySide6)."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

pytest.importorskip("PySide6")

WATER_XYZ = "3\n\nO 0 0 0\nH 0.758602 0 0.504284\nH 0.758602 0 -0.504284\n"


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def test_dialog_builds_and_previews():
    app = _app()
    from openmolcas_input_generator.main_dialog import OpenMolcasInputDialog

    dialog = OpenMolcasInputDialog()
    dialog.xyz_edit.setPlainText(WATER_XYZ)
    dialog._refresh_preview()
    assert dialog.preview.toPlainText().startswith("&GATEWAY")
    settings = dialog.build_settings()
    assert len(settings.atoms) == 3
    dialog.close()
    app.processEvents()


def test_dialog_title_and_size_follow_sibling_generators():
    _app()
    import openmolcas_input_generator as plugin
    from openmolcas_input_generator.main_dialog import OpenMolcasInputDialog

    dialog = OpenMolcasInputDialog()
    assert dialog.windowTitle() == f"{plugin.PLUGIN_NAME} v{plugin.PLUGIN_VERSION}"
    assert dialog.width() >= 900
    dialog.close()


def test_dialog_settings_roundtrip_and_persistence():
    _app()
    from openmolcas_input_generator.main_dialog import OpenMolcasInputDialog
    from openmolcas_input_generator.writer import default_settings

    shared = default_settings()
    dialog = OpenMolcasInputDialog(persistent_settings=shared)
    dialog.apply_settings(
        {
            "method": "RASSCF",
            "n_act_el": 8,
            "ras2": 6,
            "caspt2": True,
            "solvent": "water",
            "job": "OPT",
            "ts_keyword": "TS",
        }
    )
    state = dialog.read_settings()
    assert state["method"] == "RASSCF"
    assert state["caspt2"] is True
    assert state["solvent"] == "water"
    assert state["job"] == "OPT"
    assert state["ts_keyword"] == "TS"
    # The preview refresh keeps the shared persistent dict in sync.
    assert shared["method"] == "RASSCF"
    assert shared["caspt2"] is True
    dialog.close()


def test_dialog_prefills_from_get_molecule():
    _app()
    from unittest.mock import MagicMock

    from openmolcas_input_generator.main_dialog import OpenMolcasInputDialog

    mol = MagicMock()
    mol.GetNumAtoms.return_value = 1
    atom = MagicMock()
    atom.GetSymbol.return_value = "He"
    atom.GetIdx.return_value = 0
    mol.GetAtoms.return_value = [atom]
    pos = MagicMock()
    pos.x, pos.y, pos.z = 0.0, 0.0, 0.0
    mol.GetConformer.return_value.GetAtomPosition.return_value = pos

    # GetFormalCharge on a MagicMock is not a real RDKit call; the
    # helper tolerates that failure, so only the XYZ text is asserted.
    dialog = OpenMolcasInputDialog(get_molecule=lambda: mol)
    assert "He" in dialog.xyz_edit.toPlainText()
    dialog.close()


# --- Charge and multiplicity come from the molecule ---


def _mol(smiles):
    Chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return mol


def _open(shared, mol):
    from openmolcas_input_generator.main_dialog import OpenMolcasInputDialog

    return OpenMolcasInputDialog(persistent_settings=shared, get_molecule=lambda: mol)


@pytest.mark.parametrize(
    "smiles, charge, multiplicity",
    [
        ("[NH4+]", 1, 1),
        ("[O-]C(=O)C([O-])=O", -2, 1),
        ("[NH3+]CC[NH3+]", 2, 1),
        ("[CH3]", 0, 2),
        ("[CH2]", 0, 3),
        ("O", 0, 1),
    ],
)
def test_charge_and_multiplicity_of_the_molecule(smiles, charge, multiplicity):
    _app()
    from openmolcas_input_generator.writer import default_settings

    # The settings are never empty: they start as the defaults.
    dialog = _open(default_settings(), _mol(smiles))
    assert (dialog.charge_spin.value(), dialog.mult_spin.value()) == (
        charge,
        multiplicity,
    )
    text = dialog.preview.toPlainText()
    assert f" Charge = {charge}\n" in text
    assert (f" ZSpin = {multiplicity - 1}\n" in text) == (multiplicity > 1)
    dialog.close()


def test_charge_of_the_last_molecule_is_not_kept():
    _app()
    from openmolcas_input_generator.writer import default_settings

    shared = default_settings()
    first = _open(shared, _mol("[CH3]"))
    first.charge_spin.setValue(1)
    first.mult_spin.setValue(1)
    first.basis_combo.setCurrentText("cc-pVTZ")
    first.close()

    second = _open(shared, _mol("O"))
    assert (second.charge_spin.value(), second.mult_spin.value()) == (0, 1)
    assert second.basis_combo.currentText() == "cc-pVTZ"
    second.close()


def test_typed_values_are_kept_for_the_same_molecule():
    _app()
    import json

    from openmolcas_input_generator.writer import default_settings

    shared = default_settings()
    first = _open(shared, _mol("O"))
    first.mult_spin.setValue(3)
    first.close()

    # Also after the project was saved and loaded.
    shared = json.loads(json.dumps(shared))
    second = _open(shared, _mol("O"))
    assert second.mult_spin.value() == 3
    second.close()


def test_charge_of_hand_edited_coordinates_is_not_kept():
    _app()
    from openmolcas_input_generator.writer import default_settings

    shared = default_settings()
    water = _mol("O")
    first = _open(shared, water)
    first.xyz_edit.setPlainText("2\n\nO 0 0 0\nH 0 0 0.97\n")
    first.charge_spin.setValue(-1)
    first.close()
    second = _open(shared, water)
    assert second.charge_spin.value() == 0
    second.close()


class _Context:
    def __init__(self, molecule):
        self.current_molecule = molecule
        self.windows = {}

    def add_export_action(self, _label, callback):
        self.open = callback

    def register_save_handler(self, fn):
        self.save = fn

    def register_load_handler(self, fn):
        self.load = fn

    def register_document_reset_handler(self, fn):
        self.reset = fn

    def get_window(self, window_id):
        return self.windows.get(window_id)

    def register_window(self, window_id, window):
        self.windows[window_id] = window

    def get_main_window(self):
        return None


def _plugin_with(molecule, monkeypatch):
    import openmolcas_input_generator as plugin
    from openmolcas_input_generator.writer import default_settings

    context = _Context(molecule)
    monkeypatch.setattr(plugin, "_context", None)
    monkeypatch.setattr(plugin, "_dialog_opened", False)
    monkeypatch.setattr(plugin, "current_settings", default_settings())
    plugin.initialize(context)
    return plugin, context


def test_loaded_project_keeps_its_typed_multiplicity(monkeypatch):
    _app()
    from openmolcas_input_generator.writer import default_settings

    water, methyl = _mol("O"), _mol("[CH3]")
    saved = default_settings()
    dialog = _open(saved, water)
    dialog.mult_spin.setValue(3)
    dialog.close()

    plugin, context = _plugin_with(methyl, monkeypatch)
    context.open()
    # Coordinates edited in a closed window have no say in the next project.
    dialog = context.windows[plugin.WINDOW_ID]
    dialog.xyz_edit.setPlainText("1\n\nHe 0 0 0\n")
    dialog.close()

    # The host calls the load handler before it shows the new molecule.
    context.load({"settings": saved})
    context.current_molecule = water
    context.open()
    dialog = context.windows[plugin.WINDOW_ID]
    assert (dialog.charge_spin.value(), dialog.mult_spin.value()) == (0, 3)
    dialog.close()

    # A project of an earlier version does not say what its charge is for.
    old = {**default_settings(), "charge": 0}
    context.load({"settings": old})
    context.current_molecule = _mol("[NH3+]CC[NH3+]")
    context.open()
    dialog = context.windows[plugin.WINDOW_ID]
    assert dialog.charge_spin.value() == 2
    dialog.close()


def test_root_to_optimize_is_remembered():
    _app()
    from openmolcas_input_generator.main_dialog import OpenMolcasInputDialog
    from openmolcas_input_generator.writer import default_settings

    shared = default_settings()
    del shared["relax_root"]  # settings saved by an earlier version
    dialog = OpenMolcasInputDialog(persistent_settings=shared)
    assert dialog.relaxroot_spin.value() == 1
    dialog.relaxroot_spin.setValue(2)
    dialog.close()
    dialog = OpenMolcasInputDialog(persistent_settings=shared)
    assert dialog.build_settings().relax_root == 2
    dialog.close()


# --- The molecule and the project as they are now ---


def _symbols(dialog):
    return [line.split()[0] for line in dialog.xyz_edit.toPlainText().splitlines()[2:]]


@pytest.fixture
def opened(monkeypatch):
    _app()
    plugin, context = _plugin_with(_mol("O"), monkeypatch)
    context.open()
    dialog = context.windows[plugin.WINDOW_ID]
    yield context, dialog
    dialog.close()


def test_menu_entry_updates_an_open_window(opened):
    context, dialog = opened
    context.current_molecule = _mol("[NH4+]")
    context.open()
    assert _symbols(dialog) == ["N", "H", "H", "H", "H"]
    assert " Charge = 1\n" in dialog.preview.toPlainText()


def test_coming_back_to_the_window_updates_it(opened):
    from PySide6.QtCore import QEvent
    from PySide6.QtWidgets import QApplication

    context, dialog = opened
    context.current_molecule = _mol("[CH3]")
    QApplication.sendEvent(dialog, QEvent(QEvent.Type.WindowActivate))
    assert _symbols(dialog) == ["C", "H", "H", "H"]
    assert dialog.mult_spin.value() == 2
    context.current_molecule = None
    QApplication.sendEvent(dialog, QEvent(QEvent.Type.WindowActivate))
    assert "no 3D molecule" in dialog.molecule_note.text()


def test_save_writes_the_molecule_as_it_is_now(opened, monkeypatch, tmp_path):
    from PySide6.QtWidgets import QFileDialog

    context, dialog = opened
    target = tmp_path / "molcas.input"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args: (str(target), ""))
    context.current_molecule.GetConformer().SetAtomPosition(0, (0.0, 0.0, 9.5))
    dialog._save()
    assert " O 0.000000 0.000000 9.500000\n" in target.read_text(encoding="utf-8")


def test_hand_edited_coordinates_are_kept_until_reload(opened):
    context, dialog = opened
    dialog.xyz_edit.setPlainText("1\n\nHe 0 0 0\n")
    context.current_molecule = _mol("[NH4+]")
    context.open()
    assert _symbols(dialog) == ["He"]
    assert "edited by hand" in dialog.molecule_note.text()
    dialog.reload_button.click()
    assert _symbols(dialog) == ["N", "H", "H", "H", "H"]
    assert dialog.molecule_note.isHidden()


def test_project_settings_survive_without_opening_the_dialog(monkeypatch):
    _plugin, context = _plugin_with(None, monkeypatch)
    context.load({"settings": {"basis": "cc-pVQZ"}})
    assert context.save()["settings"]["basis"] == "cc-pVQZ"


def test_loaded_project_replaces_the_previous_one_in_an_open_window(opened):
    context, dialog = opened
    dialog.basis_combo.setCurrentText("cc-pVTZ")
    dialog.solvent_combo.setCurrentText("water")
    dialog.xyz_edit.setPlainText("1\n\nHe 0 0 0\n")
    # An older or shorter record: what it does not say is the default.
    context.load({"settings": {"basis": "cc-pVQZ"}})
    context.current_molecule = _mol("[CH3]")
    context.open()
    assert _symbols(dialog) == ["C", "H", "H", "H"]
    assert dialog.mult_spin.value() == 2
    saved = context.save()["settings"]
    assert (saved["basis"], saved["solvent"]) == ("cc-pVQZ", "")


def test_automatic_values_are_labelled(opened):
    _context, dialog = opened
    assert dialog.inactive_spin.text() == "automatic"
    assert dialog.mp2_freeze_spin.text().startswith("automatic")
    dialog.method_combo.setCurrentText("MP2")
    assert "FREEze" not in dialog.preview.toPlainText()
    dialog.mp2_all_electron_check.setChecked(True)
    assert " FREEze = 0" in dialog.preview.toPlainText()


def test_ghost_atom_is_refused_and_not_counted():
    from openmolcas_input_generator.main_dialog import (
        charge_and_multiplicity,
        charge_signature,
        mol_to_xyz,
    )
    from openmolcas_input_generator.writer import (
        MolcasSettings,
        generate_input,
        parse_xyz,
    )

    mol = _mol("O")
    mol.GetAtomWithIdx(1).SetProp("custom_symbol", "H:")
    assert charge_and_multiplicity(mol) == (0, 2)
    assert [entry[0] for entry in charge_signature(mol)] == [8, 0, 1]
    atoms = parse_xyz(mol_to_xyz(mol)[0])
    with pytest.raises(ValueError, match="ghost atom"):
        generate_input(MolcasSettings(atoms=atoms))


def test_stored_findts_becomes_the_ts_search():
    _app()
    dialog = _open({"job": "OPT", "ts_keyword": "FindTS"}, _mol("O"))
    assert dialog.read_settings()["ts_keyword"] == "TS"
    dialog.close()
