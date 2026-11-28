"""Golden tests for the pure-Python OpenMolcas input generator."""

import pytest

from openmolcas_input_generator.writer import (
    BASIS_SETS,
    SOLVENTS,
    Atom,
    MolcasSettings,
    generate_input,
    parse_xyz,
)

WATER = [
    Atom("O", 0.0, 0.0, 0.0),
    Atom("H", 0.758602, 0.0, 0.504284),
    Atom("H", 0.758602, 0.0, -0.504284),
]

GATEWAY_WATER = """&GATEWAY
 Title = OpenMolcas calculation
 Coord
 3
 O 0.000000 0.000000 0.000000
 H 0.758602 0.000000 0.504284
 H 0.758602 0.000000 -0.504284
 Basis = ANO-RCC-VDZP
 Group = C1
"""


def test_sp_hf():
    expected = GATEWAY_WATER + """&SEWARD
&SCF
 Charge = 0
"""
    assert generate_input(MolcasSettings(atoms=WATER)) == expected


def test_sp_dft_b3lyp():
    expected = GATEWAY_WATER + """&SEWARD
&SCF
 Charge = 0
 KSDFT = B3LYP
"""
    settings = MolcasSettings(atoms=WATER, method="DFT", functional="B3LYP")
    assert generate_input(settings) == expected


def test_sp_uhf_triplet():
    expected = GATEWAY_WATER + """&SEWARD
&SCF
 Charge = 0
 UHF
 ZSpin = 2
"""
    settings = MolcasSettings(atoms=WATER, multiplicity=3)
    assert generate_input(settings) == expected


def test_sp_mp2():
    expected = GATEWAY_WATER + """&SEWARD
&SCF
 Charge = 0
&MBPT2
"""
    settings = MolcasSettings(atoms=WATER, method="MP2")
    assert generate_input(settings) == expected


def test_sp_rasscf_cas_8_6():
    expected = GATEWAY_WATER + """&SEWARD
&RASSCF
 Charge = 0
 Spin = 1
 nActEl = 8
 RAS2 = 6
 CIRoot = 1 1; 1
"""
    settings = MolcasSettings(atoms=WATER, method="RASSCF", n_act_el=8, ras2=6)
    assert generate_input(settings) == expected


def test_sp_rasscf_state_average():
    settings = MolcasSettings(
        atoms=WATER, method="RASSCF", n_act_el=8, ras2=6, ci_roots=3, multiplicity=3
    )
    text = generate_input(settings)
    assert " Spin = 3\n" in text
    assert " CIRoot = 3 3 1\n" in text


def test_opt_dft_loop():
    expected = GATEWAY_WATER + """>>> Do While
&SEWARD
&SCF
 Charge = 0
 KSDFT = B3LYP
&SLAPAF
>>> EndDo
"""
    settings = MolcasSettings(atoms=WATER, method="DFT", job="OPT")
    assert generate_input(settings) == expected


def test_freq_hf():
    expected = GATEWAY_WATER + """&SEWARD
&SCF
 Charge = 0
&MCKINLEY
"""
    settings = MolcasSettings(atoms=WATER, job="FREQ")
    assert generate_input(settings) == expected


def test_coord_file_and_ricd():
    settings = MolcasSettings(coord_file="water.xyz", ricd=True, title="Water")
    expected = """&GATEWAY
 Title = Water
 Coord = water.xyz
 Basis = ANO-RCC-VDZP
 Group = C1
 RICD
&SEWARD
&SCF
 Charge = 0
"""
    assert generate_input(settings) == expected


def test_parse_xyz_roundtrip():
    atoms = parse_xyz("3\nwater\nO 0 0 0\nH 0.758602 0 0.504284\nH 0.758602 0 -0.504284\n")
    assert atoms == WATER


def test_validation_errors():
    with pytest.raises(ValueError):
        generate_input(MolcasSettings())  # no atoms, no coord file
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, method="CCSD"))
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, method="RASSCF"))  # no active space
    with pytest.raises(ValueError):
        # TPSSh is not a verified native KSDFT keyword in the manual.
        generate_input(MolcasSettings(atoms=WATER, method="DFT", functional="TPSSh"))


# --- Expansion (manual-verified famous features) ---


def test_basis_presets_include_correlation_consistent():
    # UG 4.2.59 basis library: cc-pVXZ (X=D,T,Q), aug-cc-pVXZ (X=D,T),
    # plus the segmented Pople sets.
    for label in (
        "cc-pVDZ",
        "cc-pVTZ",
        "cc-pVQZ",
        "aug-cc-pVDZ",
        "aug-cc-pVTZ",
        "3-21G",
        "4-31G",
        "6-31G",
        "6-31G**",
    ):
        assert label in BASIS_SETS


def test_sp_caspt2():
    settings = MolcasSettings(
        atoms=WATER, method="RASSCF", n_act_el=8, ras2=6, caspt2=True
    )
    text = generate_input(settings)
    # Default IPEA shift (0.25) is the manual default and is not written.
    assert text.endswith("&CASPT2\n")
    assert "&RASSCF" in text.split("&CASPT2")[0]


def test_caspt2_multistate_shifts():
    settings = MolcasSettings(
        atoms=WATER,
        method="RASSCF",
        n_act_el=8,
        ras2=6,
        ci_roots=3,
        caspt2=True,
        caspt2_multistate=True,
        caspt2_ipea=0.3,
        caspt2_imag=0.2,
    )
    text = generate_input(settings)
    assert " MULTistate = 3 1 2 3\n" in text
    assert " IPEAshift = 0.3\n" in text
    assert " IMAGinary = 0.2\n" in text


def test_rasscf_full_ras_space():
    settings = MolcasSettings(
        atoms=WATER,
        method="RASSCF",
        n_act_el=8,
        ras1_holes=1,
        ras3_electrons=1,
        inactive=1,
        ras1_orbs=1,
        ras2=6,
        ras3_orbs=1,
    )
    text = generate_input(settings)
    assert " nActEl = 8 1 1\n" in text
    assert " Inactive = 1\n" in text
    assert " Ras1 = 1\n" in text
    assert " RAS2 = 6\n" in text
    assert " Ras3 = 1\n" in text


def test_solvent_pcm_block():
    settings = MolcasSettings(atoms=WATER, solvent="Water")  # case-insensitive
    text = generate_input(settings)
    block = " RF-Input\n PCM-model\n SOLVent = water\n End of RF-Input\n"
    assert block in text
    assert text.index("End of RF-Input") < text.index("&SEWARD")
    assert "water" in SOLVENTS


def test_caspt2_solvent_adds_rfpert():
    settings = MolcasSettings(
        atoms=WATER,
        method="RASSCF",
        n_act_el=8,
        ras2=6,
        caspt2=True,
        solvent="acetone",
    )
    assert generate_input(settings).endswith("&CASPT2\n RFPErt\n")


def test_cd_threshold():
    settings = MolcasSettings(atoms=WATER, ricd=True, cd_threshold=1e-7)
    text = generate_input(settings)
    assert " RICD\n CDTHreshold = 1.0E-07\n" in text


def test_mp2_freeze():
    settings = MolcasSettings(atoms=WATER, method="MP2", mp2_freeze=2)
    assert generate_input(settings).endswith("&MBPT2\n FREEze = 2\n")


def test_opt_ts_search():
    settings = MolcasSettings(atoms=WATER, job="OPT", ts_keyword="TS")
    text = generate_input(settings)
    assert "&SLAPAF\n TS\n>>> EndDo\n" in text
    settings = MolcasSettings(atoms=WATER, job="OPT", ts_keyword="FindTS")
    assert "&SLAPAF\n FindTS\n" in generate_input(settings)


def test_rassi_spin_orbit():
    settings = MolcasSettings(
        atoms=WATER, method="RASSCF", n_act_el=8, ras2=6, ci_roots=2, rassi_so=True
    )
    text = generate_input(settings)
    assert " AMFI\n" in text  # GATEWAY spin-orbit integrals request
    assert text.endswith("&RASSI\n NROFjobiph = 1 2; 1 2\n Spinorbit\n Ejob\n")


def test_expansion_validation_errors():
    base = {"atoms": WATER, "method": "RASSCF", "n_act_el": 8, "ras2": 6}
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, caspt2=True))  # needs RASSCF
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, solvent="dmso"))  # not the manual name
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, cd_threshold=1e-5))  # needs RICD
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, ts_keyword="TS"))  # needs OPT
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(atoms=WATER, mp2_freeze=1))  # needs MP2
    with pytest.raises(ValueError):
        generate_input(MolcasSettings(caspt2=True, caspt2_multistate=True, **base))
    with pytest.raises(ValueError):
        # RASSI spin-orbit is not combined with CASPT2.
        generate_input(MolcasSettings(caspt2=True, rassi_so=True, **base))
