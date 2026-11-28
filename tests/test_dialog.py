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
