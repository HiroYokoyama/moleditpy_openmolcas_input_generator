"""Metadata and CLI tests."""

import ast
from pathlib import Path

import openmolcas_input_generator as plugin

ROOT = Path(__file__).resolve().parent.parent


def test_plugin_metadata():
    assert plugin.PLUGIN_NAME == "OpenMolcas Input Generator"
    assert plugin.PLUGIN_VERSION == "0.1.4"
    assert plugin.PLUGIN_LICENSE == "LGPL-3.0-or-later"
    # One-name rule: package folder == registry id, a valid identifier.
    assert plugin.__name__ == "openmolcas_input_generator"
    assert plugin.__name__.isidentifier()


def test_metadata_matches_non_pro_generator_conventions():
    # Same PLUGIN_* field set as the sibling repo generators
    # (VASP / CP2K / Quantum ESPRESSO input generators).
    assert plugin.PLUGIN_AUTHOR == "HiroYokoyama"
    assert plugin.PLUGIN_CATEGORY == "Export"
    assert plugin.PLUGIN_TAGS == ["DFT", "Generator"]
    assert plugin.PLUGIN_DEPENDENCIES == ["rdkit", "PySide6-Essentials"]
    assert plugin.PLUGIN_SUPPORTED_MOLEDITPY_VERSION == ">=5.0.0, <6.0.0"
    assert plugin.PLUGIN_DESCRIPTION.strip()
    assert plugin.WINDOW_ID == "openmolcas_input_generator_dialog"


class _FakeContext:
    """Minimal host context capturing the initialize() registrations."""

    def __init__(self):
        self.export_actions = []
        self.handlers = {}

    def add_export_action(self, label, callback):
        self.export_actions.append((label, callback))

    def register_save_handler(self, fn):
        self.handlers["save"] = fn

    def register_load_handler(self, fn):
        self.handlers["load"] = fn

    def register_document_reset_handler(self, fn):
        self.handlers["reset"] = fn

    def get_window(self, window_id):
        return None

    def get_main_window(self):
        return None


def test_initialize_registers_export_action_and_state_handlers():
    context = _FakeContext()
    plugin.initialize(context)
    assert [label for label, _ in context.export_actions] == [
        "OpenMolcas Input (.input)..."
    ]
    assert set(context.handlers) == {"save", "load", "reset"}
    # run() is the host's Plugins-menu entry point (manual 7.1).
    assert callable(plugin.run)
    # No dialog was opened, so the save handler reports no state.
    assert context.handlers["save"]() == {}


def test_version_matches_pyproject_source():
    # PLUGIN_VERSION must be a plain literal in __init__.py so the
    # release verify step (scripts/release_common.py) can read it.
    tree = ast.parse((ROOT / "openmolcas_input_generator" / "__init__.py").read_text())
    values = [
        ast.literal_eval(node.value)
        for node in tree.body
        if isinstance(node, ast.Assign)
        and any(
            isinstance(t, ast.Name) and t.id == "PLUGIN_VERSION" for t in node.targets
        )
    ]
    assert values == ["0.1.4"]


def test_cli_generate(tmp_path, capsys):
    xyz = tmp_path / "water.xyz"
    xyz.write_text("3\n\nO 0 0 0\nH 0.758602 0 0.504284\nH 0.758602 0 -0.504284\n")
    from openmolcas_input_generator.__main__ import main

    assert main(["generate", str(xyz), "--method", "DFT"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("&GATEWAY")
    assert " KSDFT = B3LYP\n" in out


def test_cli_expansion_flags(tmp_path, capsys):
    xyz = tmp_path / "water.xyz"
    xyz.write_text("3\n\nO 0 0 0\nH 0.758602 0 0.504284\nH 0.758602 0 -0.504284\n")
    from openmolcas_input_generator.__main__ import main

    rc = main(
        [
            "generate",
            str(xyz),
            "--method",
            "RASSCF",
            "--nactel",
            "8",
            "--ras2",
            "6",
            "--caspt2",
            "--solvent",
            "water",
            "--ricd",
            "--cd-threshold",
            "1e-7",
        ]
    )
    assert rc == 0
    out = capsys.readouterr().out
    assert " CDTHreshold = 1.0E-07\n" in out
    assert " SOLVent = water\n" in out
    assert out.endswith("&CASPT2\n RFPErt\n")


def test_cli_root_to_optimize(tmp_path, capsys):
    xyz = tmp_path / "water.xyz"
    xyz.write_text("3\n\nO 0 0 0\nH 0.758602 0 0.504284\nH 0.758602 0 -0.504284\n")
    from openmolcas_input_generator.__main__ import main

    args = ["generate", str(xyz), "--method", "RASSCF", "--nactel", "4"]
    args += ["--ras2", "4", "--ciroots", "3", "--job", "OPT", "--rlxroot", "2"]
    assert main(args) == 0
    assert " RLXRoot = 2\n" in capsys.readouterr().out
