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


def test_loaded_project_keeps_its_typed_multiplicity(monkeypatch):
    _app()
    import openmolcas_input_generator as plugin
    from openmolcas_input_generator.writer import default_settings

    water, methyl = _mol("O"), _mol("[CH3]")
    saved = default_settings()
    dialog = _open(saved, water)
    dialog.mult_spin.setValue(3)
    dialog.close()

    class Context:
        current_molecule = methyl

        def __init__(self):
            self.windows = {}
            self.handlers = {}

        def add_export_action(self, _label, callback):
            self.open = callback

        def register_save_handler(self, fn):
            pass

        def register_load_handler(self, fn):
            self.load = fn

        def register_document_reset_handler(self, fn):
            pass

        def get_window(self, window_id):
            return self.windows.get(window_id)

        def register_window(self, window_id, window):
            self.windows[window_id] = window

        def get_main_window(self):
            return None

    context = Context()
    monkeypatch.setattr(plugin, "_context", None)
    monkeypatch.setattr(plugin, "_dialog_opened", False)
    monkeypatch.setattr(plugin, "current_settings", default_settings())
    plugin.initialize(context)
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
