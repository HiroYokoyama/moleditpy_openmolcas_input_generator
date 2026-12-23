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


def test_findts_is_refused_without_its_constraints():
    settings = MolcasSettings(atoms=WATER, job="OPT", ts_keyword="FindTS")
    with pytest.raises(ValueError, match="FindTS"):
        generate_input(settings)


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


# --- Input that OpenMolcas accepts, for the state that was asked for ---


def _read_like_openmolcas(text):
    """Atoms and units as Read_XYZ (src/gateway_util/xyz.F90) sees them."""
    lines = text.splitlines()
    start = lines.index(" Coord")
    count = int(lines[start + 1])
    comment = lines[start + 2]
    atoms = []
    for line in lines[start + 3 : start + 3 + count]:
        label, x, y, z = line.split()
        atoms.append(Atom(label, float(x), float(y), float(z)))
    return atoms, comment


def test_inline_coordinates_have_the_comment_line():
    # A title with a unit in it must not reach the comment line.
    text = generate_input(MolcasSettings(atoms=WATER, title="water in bohr"))
    atoms, comment = _read_like_openmolcas(text)
    assert atoms == WATER
    assert comment == ""


@pytest.mark.parametrize(
    "charge, multiplicity, fits",
    [(0, 1, True), (0, 3, True), (2, 1, True), (1, 2, True), (0, 2, False),
     (1, 1, False), (0, 13, False), (10, 1, False)],
)
def test_charge_and_multiplicity_must_fit_the_electrons(charge, multiplicity, fits):
    settings = MolcasSettings(atoms=WATER, charge=charge, multiplicity=multiplicity)
    if fits:
        assert f" Charge = {charge}\n" in generate_input(settings)
    else:
        with pytest.raises(ValueError, match="do not fit"):
            generate_input(settings)


def test_electron_check_reads_numbered_labels_and_skips_unknown_ones():
    hydrogen = [Atom("H1", 0.0, 0.0, 0.0), Atom("H2", 0.0, 0.0, 0.74)]
    generate_input(MolcasSettings(atoms=hydrogen))
    with pytest.raises(ValueError, match="do not fit 2 electrons"):
        generate_input(MolcasSettings(atoms=hydrogen, multiplicity=2))
    generate_input(MolcasSettings(atoms=[Atom("X", 0.0, 0.0, 0.0)], multiplicity=2))
    generate_input(MolcasSettings(coord_file="radical.xyz", multiplicity=2))


@pytest.mark.parametrize("job", ["SP", "OPT", "FREQ"])
@pytest.mark.parametrize("open_shell", [{"multiplicity": 3}, {"uhf": True}])
def test_open_shell_mp2_is_refused(job, open_shell):
    with pytest.raises(ValueError, match="closed shells only"):
        generate_input(MolcasSettings(atoms=WATER, method="MP2", job=job, **open_shell))


CAS = {"atoms": WATER, "method": "RASSCF", "n_act_el": 4, "ras2": 4}


@pytest.mark.parametrize("job", ["OPT", "FREQ"])
@pytest.mark.parametrize("caspt2", [False, True])
def test_state_average_names_the_root_to_follow(job, caspt2):
    text = generate_input(MolcasSettings(job=job, ci_roots=2, caspt2=caspt2, **CAS))
    assert " CIRoot = 2 2 1\n RLXRoot = 1\n" in text
    text = generate_input(
        MolcasSettings(job=job, ci_roots=3, relax_root=2, caspt2=caspt2, **CAS)
    )
    assert " CIRoot = 3 3 1\n RLXRoot = 2\n" in text


def test_root_to_follow_only_where_it_is_used():
    assert "RLXRoot" not in generate_input(MolcasSettings(ci_roots=3, **CAS))
    # Left over from an earlier state average: no reason to refuse.
    text = generate_input(MolcasSettings(job="OPT", relax_root=3, **CAS))
    assert "RLXRoot" not in text
    with pytest.raises(ValueError, match="there are 2 CI roots"):
        generate_input(MolcasSettings(job="OPT", ci_roots=2, relax_root=3, **CAS))


# --- Active space, frozen core, solvent and XYZ text ---


def test_inactive_count_must_give_the_charge():
    # 2 x 1 + 4 electrons: OpenMolcas calculated water as a 4+ ion.
    with pytest.raises(ValueError, match="with charge 4"):
        generate_input(MolcasSettings(inactive=1, **CAS))
    assert " Inactive = 3\n" in generate_input(MolcasSettings(inactive=3, **CAS))
    assert "Inactive" not in generate_input(MolcasSettings(**CAS))  # automatic
    cation = {**CAS, "n_act_el": 3, "charge": 1, "multiplicity": 2}
    assert " Inactive = 3\n" in generate_input(MolcasSettings(inactive=3, **cation))


def test_inactive_count_is_not_judged_for_a_typed_basis():
    # It may have an ECP, which takes away electrons.
    generate_input(MolcasSettings(inactive=1, basis="H.ECP.somebody", **CAS))


@pytest.mark.parametrize(
    "method", [{}, {"method": "RASSCF", "n_act_el": 4, "ras2": 4}]
)
def test_solvent_frequencies_refused_without_a_solvent_hessian(method):
    base = {"atoms": WATER, "solvent": "water", **method}
    with pytest.raises(ValueError, match="frequencies in a PCM solvent"):
        generate_input(MolcasSettings(job="FREQ", **base))
    for job in ("SP", "OPT"):
        generate_input(MolcasSettings(job=job, **base))
    generate_input(MolcasSettings(atoms=WATER, solvent="water", method="DFT", job="FREQ"))


def test_all_electron_mp2_is_written():
    # Without FREEze the core is frozen.
    settings = MolcasSettings(atoms=WATER, method="MP2", mp2_all_electron=True)
    assert generate_input(settings).endswith("&MBPT2\n FREEze = 0\n")
    settings.mp2_freeze = 1
    with pytest.raises(ValueError, match="exclude each other"):
        generate_input(settings)


def test_parse_xyz_does_not_lose_an_atom():
    more = "O 0 0 0\nH 0 0 1\nH 0 1 0\nHe 0 0 5\n"
    for text in ("3\n\n" + more, "3\ncomment\n" + more, "3\n" + more):
        with pytest.raises(ValueError, match="more atom lines"):
            parse_xyz(text)
        atoms = parse_xyz(text.replace("3", "4", 1))
        assert [atom.symbol for atom in atoms] == ["O", "H", "H", "He"]


def test_parse_xyz_reads_the_first_frame_and_skips_blank_lines():
    frame = "2\n\nH 0 0 0\n\nH 0 0 0.74\n"
    assert parse_xyz(frame + "2\n\nH 0 0 0\nH 0 0 0.80\n") == [
        Atom("H", 0.0, 0.0, 0.0),
        Atom("H", 0.0, 0.0, 0.74),
    ]
    with pytest.raises(ValueError, match="declares 3 atoms, found 2"):
        parse_xyz("3\n\nH 0 0 0\nH 0 0 0.74\n")
