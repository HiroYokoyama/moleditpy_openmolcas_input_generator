"""Pure-Python OpenMolcas input generation (no Qt imports).

Every keyword emitted here was verified against the official OpenMolcas
manual (Molcas Manual, version 26.10, molcas.gitlab.io/OpenMolcas).
See design.md for the verified keyword table, sources, and the list of
items that were deliberately excluded as unverified.
"""

import re
from dataclasses import dataclass, field

# Element symbols in atomic-number order (index + 1 == Z).
_SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe "
    "Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In "
    "Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf "
    "Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am "
    "Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
)
ELEMENTS = _SYMBOLS.split()

# Basis-set labels verified in the manual: GATEWAY users guide
# (BASIS example "STO-3G, H.6-31G*", default ANO-S-MB, "ANO-L-VTZP"
# example), the problem-based tutorials (STO-3G, ANO-S-MB, ANO-S-VDZ),
# the first-CASSCF tutorial (ANO-R1), the basis library listing
# (ANO-RCC-VDZ / VDZP / VTZP / VQZP) and the basis library page
# (UG 4.2.59: segmented sets "STO-3G, 3-21G 4-31G, 6-31G, 6-31G*,
# 6-31G**, cc-pVXZ (X=D,T,Q), and aug-cc-pVXZ (X=D,T)"; cc-pVTZ is also
# used verbatim in the NEVPT2 tutorial, Tut. 3.3.9).
BASIS_SETS = [
    "ANO-RCC-VDZP",
    "ANO-RCC-VTZP",
    "ANO-RCC-VDZ",
    "ANO-RCC-VQZP",
    "ANO-S-MB",
    "ANO-S-VDZ",
    "ANO-S-VDZP",
    "ANO-L-VTZP",
    "ANO-R1",
    "cc-pVDZ",
    "cc-pVTZ",
    "cc-pVQZ",
    "aug-cc-pVDZ",
    "aug-cc-pVTZ",
    "STO-3G",
    "3-21G",
    "4-31G",
    "6-31G",
    "6-31G*",
    "6-31G**",
]

# Native KSDFT functional keywords listed in the SCF users guide,
# section "DFT functionals" (4.2.51.4.2.1) and the SCF tutorial list.
# TPSSh is NOT in that list and is therefore not offered (see design.md).
FUNCTIONALS = [
    "B3LYP",
    "B3LYP5",
    "PBE",
    "PBE0",
    "BLYP",
    "BPBE",
    "M06",
    "M062X",
    "M06L",
    "M06HF",
    "SVWN",
    "TLYP",
]

# Solvents implemented for the PCM reaction-field model, GATEWAY users
# guide 4.2.20.1.5 (RF-Input). Names are the manual's table spellings,
# lower case.
SOLVENTS = [
    "water",
    "dimethylsulfoxide",
    "nitromethane",
    "acetonitrile",
    "methanol",
    "ethanol",
    "acetone",
    "isoquinoline",
    "dichloroethane",
    "quinoline",
    "methylenchloride",
    "tetrahydrofuran",
    "aniline",
    "chlorobenzene",
    "chloroform",
    "ethylether",
    "toluene",
    "benzene",
    "carbontetrachloride",
    "cyclohexane",
    "heptane",
]

METHODS = ["HF", "DFT", "MP2", "RASSCF"]
JOBS = ["SP", "OPT", "FREQ"]
TS_KEYWORDS = ["TS"]


@dataclass
class Atom:
    symbol: str
    x: float
    y: float
    z: float


@dataclass
class MolcasSettings:
    """Settings for one OpenMolcas input file."""

    atoms: list = field(default_factory=list)  # list[Atom]
    title: str = "OpenMolcas calculation"
    basis: str = "ANO-RCC-VDZP"
    coord_file: str = ""  # if set, Coord = <file> instead of inline XYZ
    group: str = "C1"
    ricd: bool = False
    cd_threshold: float = 0.0  # GATEWAY CDTHreshold; 0 = manual default
    solvent: str = ""  # GATEWAY RF-Input PCM solvent; "" = gas phase
    method: str = "HF"  # HF | DFT | MP2 | RASSCF
    functional: str = "B3LYP"  # KSDFT keyword, DFT only
    charge: int = 0
    multiplicity: int = 1
    uhf: bool = False  # force UHF even for a singlet
    mp2_freeze: int = 0  # &MBPT2 FREEze (total frozen occupied orbitals); 0 = default
    mp2_all_electron: bool = False  # FREEze = 0; without it the core is frozen
    # RASSCF active space. With ras1_holes = ras3_electrons = 0 and no
    # RAS1/RAS3 orbital counts, nActEl is the single-number form and the
    # calculation is a CASSCF.
    n_act_el: int = 0
    ras2: int = 0
    ci_roots: int = 1
    relax_root: int = 1  # RLXRoot: root followed by OPT / FREQ, ci_roots > 1
    inactive: int = 0  # INACTIVE orbitals (single count: group is C1)
    ras1_orbs: int = 0  # RAS1 orbital count (single count: group is C1)
    ras3_orbs: int = 0  # RAS3 orbital count (single count: group is C1)
    ras1_holes: int = 0  # max holes in RAS1 (nActEl second number)
    ras3_electrons: int = 0  # max electrons in RAS3 (nActEl third number)
    # CASPT2 on top of the RASSCF reference.
    caspt2: bool = False
    caspt2_ipea: float = 0.25  # IPEAshift; manual default, emitted if changed
    caspt2_imag: float = 0.0  # IMAGinary shift; 0 = not emitted
    caspt2_multistate: bool = False  # MULTistate over all ci_roots
    # Single-JOBIPH spin-orbit RASSI after the RASSCF (SP only).
    rassi_so: bool = False
    # SLAPAF transition-state search keyword: "" | "TS".
    ts_keyword: str = ""
    job: str = "SP"  # SP | OPT | FREQ


def default_settings():
    """Dialog-shaped default settings (the non-Pro generators' pattern).

    Keys mirror the dialog's read_settings()/apply_settings() dict; the
    plugin package keeps one shared copy for project save/load.
    """
    return {
        "title": "OpenMolcas calculation",
        "method": "HF",
        "functional": "B3LYP",
        "basis": "ANO-RCC-VDZP",
        "job": "SP",
        "charge": 0,
        "multiplicity": 1,
        "uhf": False,
        "ricd": False,
        "cd_threshold": 0.0,
        "solvent": "",
        "mp2_freeze": 0,
        "mp2_all_electron": False,
        "ts_keyword": "",
        "n_act_el": 0,
        "ras2": 0,
        "ci_roots": 1,
        "relax_root": 1,
        "inactive": 0,
        "ras1_orbs": 0,
        "ras3_orbs": 0,
        "ras1_holes": 0,
        "ras3_electrons": 0,
        "caspt2": False,
        "caspt2_ipea": 0.25,
        "caspt2_imag": 0.0,
        "caspt2_multistate": False,
        "rassi_so": False,
    }


def _is_atom_line(line):
    """True if the line reads as an element label and three coordinates."""
    parts = line.split()
    if len(parts) < 4:
        return False
    label = re.sub(r"\d+$", "", parts[0].split(".")[0]).capitalize()
    try:
        [float(value) for value in parts[1:4]]
    except ValueError:
        return False
    return label in ELEMENTS


def parse_xyz(text):
    """Parse XYZ text (count line, comment line, atom lines) into Atoms."""
    lines = text.strip().splitlines()
    if not lines:
        raise ValueError("Empty XYZ text")
    try:
        count = int(lines[0].split()[0])
    except (ValueError, IndexError):
        raise ValueError("First XYZ line must be the atom count") from None
    # The comment line may be blank, and some files leave it out.
    has_comment = len(lines) > 1 and not _is_atom_line(lines[1])
    body = [ln for ln in lines[2 if has_comment else 1 :] if ln.strip()]
    if len(body) > count and _is_atom_line(body[count]):
        raise ValueError(
            f"XYZ declares {count} atoms, but more atom lines follow: "
            "correct the count in the first line"
        )
    atoms = []
    for ln in body[:count]:
        parts = ln.split()
        if len(parts) < 4:
            raise ValueError(f"Bad XYZ line: {ln!r}")
        symbol = parts[0].split(".")[0]  # tolerate Molcas "El.Basis" labels
        atoms.append(
            Atom(symbol.capitalize(), float(parts[1]), float(parts[2]), float(parts[3]))
        )
    if len(atoms) != count:
        raise ValueError(f"XYZ declares {count} atoms, found {len(atoms)}")
    return atoms


def atoms_to_xyz(atoms, comment=""):
    lines = [str(len(atoms)), comment]
    for a in atoms:
        lines.append(f"{a.symbol} {a.x:.6f} {a.y:.6f} {a.z:.6f}")
    return "\n".join(lines)


def is_ghost_label(label):
    """True for the XYZ Editor's ghost labels: ``H:``, ``H-Bq``, ``Bq``."""
    label = str(label).strip().upper()
    return label == "BQ" or label.endswith((":", "-BQ"))


def refuse_ghosts(symbols):
    """Raise ValueError when *symbols* has a ghost atom, which is not written."""
    ghosts = [str(symbol) for symbol in symbols if is_ghost_label(symbol)]
    if ghosts:
        raise ValueError(
            f"The molecule has {len(ghosts)} ghost atom(s) ({ghosts[0]}), which this "
            "plugin cannot write. Remove them in the XYZ Editor."
        )


def _nuclear_charge(atoms):
    """Sum of the atomic numbers, or None if a label is not an element."""
    total = 0
    for atom in atoms:
        symbol = re.sub(r"\d+$", "", atom.symbol)  # numbered labels: "H1"
        if symbol not in ELEMENTS:
            return None
        total += ELEMENTS.index(symbol) + 1
    return total


def _check_electrons(s):
    """Refuse a charge and multiplicity that the atoms cannot have.

    An ECP basis takes away an even number of electrons, so the check
    holds for it too. A coordinate file is not read here.
    """
    nuclear = _nuclear_charge(s.atoms)
    if not s.atoms or nuclear is None:
        return
    electrons = nuclear - s.charge
    paired = electrons - (s.multiplicity - 1)
    if electrons < 1 or paired < 0 or paired % 2:
        raise ValueError(
            f"Charge {s.charge} and multiplicity {s.multiplicity} do not fit "
            f"{electrons} electrons"
        )


def _check_inactive(s):
    """Refuse an inactive count that would give the molecule another charge.

    With INACTIVE given, OpenMolcas takes 2 x inactive + active electrons and
    ignores Charge. Only for the listed basis sets: they are all-electron,
    while a typed one may have an ECP.
    """
    nuclear = _nuclear_charge(s.atoms)
    known = {name.lower() for name in BASIS_SETS}
    if not s.inactive or not s.atoms or nuclear is None or s.basis.lower() not in known:
        return
    electrons = nuclear - s.charge
    counted = 2 * s.inactive + s.n_act_el
    if counted != electrons:
        raise ValueError(
            f"{s.inactive} inactive orbitals and {s.n_act_el} active electrons make "
            f"{counted} electrons, but the molecule has {electrons}. OpenMolcas would "
            f"calculate it with charge {nuclear - counted}. Correct the numbers, or set "
            "the inactive orbitals to 0 (automatic)"
        )


def _validate(s):
    if not s.atoms and not s.coord_file:
        raise ValueError("No atoms: provide atoms or a coordinate file")
    if s.method not in METHODS:
        raise ValueError(f"Unknown method: {s.method!r}")
    if s.job not in JOBS:
        raise ValueError(f"Unknown job: {s.job!r}")
    if not s.basis.strip():
        raise ValueError("Basis set must not be empty")
    if s.multiplicity < 1:
        raise ValueError("Multiplicity must be >= 1")
    refuse_ghosts(atom.symbol for atom in s.atoms)
    _check_electrons(s)
    if s.method == "DFT" and s.functional not in FUNCTIONALS:
        raise ValueError(
            f"Functional {s.functional!r} is not a verified native KSDFT keyword"
        )
    if s.cd_threshold < 0:
        raise ValueError("CD threshold must be >= 0")
    if s.cd_threshold and not s.ricd:
        raise ValueError("CDTHreshold needs RICD (Cholesky) enabled")
    if s.solvent and s.solvent.lower() not in SOLVENTS:
        raise ValueError(
            f"Solvent {s.solvent!r} is not in the manual's PCM solvent list"
        )
    if s.method == "MP2" and (s.multiplicity != 1 or s.uhf):
        # UG 4.2.31: "closed-shell Hartree-Fock reference". MBPT2 does not
        # stop for a UHF reference: it gives a wrong energy.
        raise ValueError(
            "MP2 in OpenMolcas is for closed shells only: it needs "
            "multiplicity 1 without UHF. For open shells use RASSCF with CASPT2"
        )
    if s.mp2_freeze and s.method != "MP2":
        raise ValueError("MBPT2 FREEze only applies to the MP2 method")
    if s.mp2_all_electron and s.method == "MP2" and s.mp2_freeze:
        raise ValueError("All-electron MP2 and frozen orbitals exclude each other")
    if s.solvent and s.job == "FREQ" and (
        s.method == "HF" or (s.method == "RASSCF" and not s.caspt2)
    ):
        # Seen with 23.10: the analytic Hessian lacks the solvent part, and
        # the run ends normally with meaningless frequencies.
        raise ValueError(
            f"{s.method} frequencies in a PCM solvent are wrong in OpenMolcas: the "
            "solvent is missing in the second derivatives. Use DFT, or no solvent"
        )
    if s.mp2_freeze < 0:
        raise ValueError("MBPT2 FREEze must be >= 0")
    if s.ts_keyword:
        if s.ts_keyword not in TS_KEYWORDS:
            raise ValueError(f"Unknown SLAPAF TS keyword: {s.ts_keyword!r}")
        if s.job != "OPT":
            raise ValueError("A SLAPAF TS search needs the OPT job")
    if s.method == "RASSCF":
        if s.n_act_el <= 0:
            raise ValueError("RASSCF needs n_act_el > 0")
        if s.ras2 <= 0:
            raise ValueError("RASSCF needs ras2 > 0")
        if s.ci_roots < 1:
            raise ValueError("RASSCF needs ci_roots >= 1")
        if _follows_root(s) and not 1 <= s.relax_root <= s.ci_roots:
            raise ValueError(
                f"Root to optimize is {s.relax_root}, but there are "
                f"{s.ci_roots} CI roots"
            )
        if min(s.inactive, s.ras1_orbs, s.ras3_orbs, s.ras1_holes, s.ras3_electrons) < 0:
            raise ValueError("RASSCF orbital/electron counts must be >= 0")
        _check_inactive(s)
    if s.caspt2:
        if s.method != "RASSCF":
            raise ValueError("CASPT2 needs a RASSCF reference")
        if s.caspt2_multistate and s.ci_roots < 2:
            raise ValueError("CASPT2 MULTistate needs ci_roots >= 2")
        if s.caspt2_ipea < 0 or s.caspt2_imag < 0:
            raise ValueError("CASPT2 shifts must be >= 0")
    if s.rassi_so:
        if s.method != "RASSCF":
            raise ValueError("RASSI spin-orbit needs a RASSCF reference")
        if s.job != "SP":
            raise ValueError("RASSI spin-orbit is emitted for single points only")
        if s.caspt2:
            raise ValueError("RASSI spin-orbit is not combined with CASPT2")


def _follows_root(s):
    """True when OPT / FREQ has to pick one root of a state average."""
    return s.method == "RASSCF" and s.ci_roots > 1 and s.job in ("OPT", "FREQ")


def _gateway_lines(s):
    lines = ["&GATEWAY", f" Title = {s.title}"]
    if s.coord_file:
        lines.append(f" Coord = {s.coord_file}")
    else:
        # Inline XYZ as in the GATEWAY users guide: atom count, comment
        # line, atom lines. The comment line is always read, so without it
        # the first atom is lost. It stays empty: "bohr" or "a.u." in it
        # would change the units.
        lines.append(" Coord")
        lines.append(f" {len(s.atoms)}")
        lines.append("")
        for a in s.atoms:
            lines.append(f" {a.symbol} {a.x:.6f} {a.y:.6f} {a.z:.6f}")
    lines.append(f" Basis = {s.basis}")
    lines.append(f" Group = {s.group}")
    if s.ricd:
        lines.append(" RICD")
        if s.cd_threshold:
            # UG 4.2.20 (CDTHreshold, default 1.0d-4); the NEVPT2
            # tutorial (Tut. 3.3.9) uses the abbreviated form CDTH.
            lines.append(f" CDTHreshold = {s.cd_threshold:.1E}")
    if s.solvent:
        # Reaction field / PCM: UG 4.2.20.1.5 — the RF-Input block is
        # compulsory, PCM-model selects PCM and SOLVent names the
        # solvent from the manual's implemented-solvent table.
        lines.append(" RF-Input")
        lines.append(" PCM-model")
        lines.append(f" SOLVent = {s.solvent.lower()}")
        lines.append(" End of RF-Input")
    if s.rassi_so:
        # AMFI mean-field spin-orbit integrals for the later RASSI:
        # UG 4.2.20.1.6 (computed by default for ANO-RCC/ANO-DK3, but
        # requested explicitly so any basis works).
        lines.append(" AMFI")
    return lines


def _scf_lines(s, method):
    """SCF block for HF / DFT / MP2 (MP2 runs an HF reference first)."""
    lines = ["&SCF", f" Charge = {s.charge}"]
    if method == "DFT":
        lines.append(f" KSDFT = {s.functional}")
    if s.uhf or s.multiplicity != 1:
        lines.append(" UHF")
        lines.append(f" ZSpin = {s.multiplicity - 1}")
    return lines


def _mbpt2_lines(s):
    lines = ["&MBPT2"]
    if s.mp2_freeze:
        # UG 4.2.31.4.1: FREEze takes one integer, the total number of
        # frozen occupied orbitals.
        lines.append(f" FREEze = {s.mp2_freeze}")
    elif s.mp2_all_electron:
        # Without the keyword the non-valence orbitals are frozen.
        lines.append(" FREEze = 0")
    return lines


def _rasscf_lines(s):
    lines = [
        "&RASSCF",
        f" Charge = {s.charge}",
        f" Spin = {s.multiplicity}",
    ]
    if s.ras1_holes or s.ras3_electrons:
        # Three-number nActEl (UG 4.2.47; Tut. 3.3.7 example
        # "Nactel= 8 1 1"): active electrons, max holes in RAS1,
        # max electrons in RAS3.
        lines.append(f" nActEl = {s.n_act_el} {s.ras1_holes} {s.ras3_electrons}")
    else:
        lines.append(f" nActEl = {s.n_act_el}")
    if s.inactive:
        # Per-symmetry counts; group is C1, so a single number
        # (Tut. 3.3.7 example "Inactive= 1").
        lines.append(f" Inactive = {s.inactive}")
    if s.ras1_orbs:
        lines.append(f" Ras1 = {s.ras1_orbs}")
    lines.append(f" RAS2 = {s.ras2}")
    if s.ras3_orbs:
        lines.append(f" Ras3 = {s.ras3_orbs}")
    if s.ci_roots == 1:
        lines.append(" CIRoot = 1 1; 1")
    else:
        # State average over the ci_roots lowest roots, equal weights:
        # the RASSCF users guide states CIROot = n n 1 is exactly that.
        lines.append(f" CIRoot = {s.ci_roots} {s.ci_roots} 1")
    if _follows_root(s):
        # UG 4.2.47 (RLXRoot). Without it OpenMolcas follows the highest
        # root. CASPT2 takes the root over from here.
        lines.append(f" RLXRoot = {s.relax_root}")
    return lines


def _caspt2_lines(s):
    lines = ["&CASPT2"]
    if s.caspt2_multistate:
        roots = " ".join(str(i) for i in range(1, s.ci_roots + 1))
        # UG 4.2.3 (MULTistate): number of states, then the root list
        # (Tut. 3.3.8 example "Multistate= 1 1").
        lines.append(f" MULTistate = {s.ci_roots} {roots}")
    if s.caspt2_ipea != 0.25:
        # IPEAshift; 0.25 is the manual default (UG 4.2.3), so it is
        # only written when the user changes it.
        lines.append(f" IPEAshift = {s.caspt2_ipea:g}")
    if s.caspt2_imag:
        # IMAGinary shift, one of the intruder-state tools (UG 4.2.3).
        lines.append(f" IMAGinary = {s.caspt2_imag:g}")
    if s.solvent:
        # RFPErt: include the GATEWAY reaction field as a perturbation
        # in the CASPT2 (UG 4.2.3).
        lines.append(" RFPErt")
    return lines


def _rassi_lines(s):
    roots = " ".join(str(i) for i in range(1, s.ci_roots + 1))
    # Tut. 3.3.10: NROFjobiph states the JOBIPH contents — number of
    # files, roots per file, then the root lists (sample:
    # "NROFjobiph= 2 1 1; 1; 1"). One RASSCF JOBIPH here, so a single
    # file holding all ci_roots roots. Spinorbit + Ejob follow the
    # spin-orbit sample input in the same section.
    return [
        "&RASSI",
        f" NROFjobiph = 1 {s.ci_roots}; {roots}",
        " Spinorbit",
        " Ejob",
    ]


def _wavefunction_lines(s):
    if s.method == "RASSCF":
        lines = _rasscf_lines(s)
        if s.caspt2:
            lines.extend(_caspt2_lines(s))
        elif s.rassi_so:
            lines.extend(_rassi_lines(s))
        return lines
    lines = _scf_lines(s, s.method)
    if s.method == "MP2":
        lines.extend(_mbpt2_lines(s))
    return lines


def generate_input(s):
    """Return the complete OpenMolcas .input text for the settings."""
    _validate(s)
    out = _gateway_lines(s)
    if s.job == "OPT":
        out.append(">>> Do While")
        out.append("&SEWARD")
        out.extend(_wavefunction_lines(s))
        out.append("&SLAPAF")
        if s.ts_keyword:
            # Mode following (Tut. 3.2.2). FindTS is not offered: it stops
            # after one geometry without constraints, which are not written.
            out.append(f" {s.ts_keyword}")
        out.append(">>> EndDo")
    else:
        out.append("&SEWARD")
        out.extend(_wavefunction_lines(s))
        if s.job == "FREQ":
            # Manual section 3.2.2: MCKINLEY computes the second
            # derivatives; MCLR (vibrational analysis) is then called
            # automatically and requires no input. There is no
            # "numerical" keyword: numerical differentiation for
            # methods without analytic Hessians is automatic.
            out.append("&MCKINLEY")
    return "\n".join(out) + "\n"
