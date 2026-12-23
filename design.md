# Design — OpenMolcas Input Generator (v0.1.0)

Scope rule for this project: **only syntax verified against the official
OpenMolcas manual** (Molcas Manual, version 26.10, at
`molcas.gitlab.io/OpenMolcas/sphinx/`) is emitted. Anything not found in
the manual is excluded and listed below — never guessed.

## Verified keyword table

### &GATEWAY (Users Guide §4.2.20; Tutorials §3.3.3)

| Item | Emitted form | Source |
|---|---|---|
| Module header | `&GATEWAY` | UG §4.2.20 |
| Title | `Title = <text>` | UG §4.2.20.1.1 (TITLE); Tut. §3.3.3 example |
| Coordinates, file | `Coord = water.xyz` | Tut. §3.3.3; Tut. §3.2.1 |
| Coordinates, inline | `Coord`, then atom count, then an empty comment line, then one `El x y z` line per atom. The comment line is always read; "bohr" or "a.u." in it changes the units, so nothing is written there | UG §4.2.20.1.2.2 (COORD: "Second line (a comment line)"); source `src/gateway_util/xyz.F90`; §3.3.3 keyword list ("Coord — File name or inline number of atoms and XYZ coordinates") |
| Basis, global | `Basis = ANO-RCC-VDZP` | UG §4.2.20.1.2.2 (BASIS keyword) |
| Basis label `6-31G*` | `Basis = STO-3G, H.6-31G*` example | UG §4.2.20.1.2.2 |
| Basis labels ANO-RCC-VDZ/VDZP/VTZP/VQZP | basis library listing (`Br.ANO-RCC-VDZP` etc., `pymolcas help_basis` output) | Molcas forum quoting the basis library; ANO-RCC-VTZP/VDZP also in common CASSCF usage (molcas_suite docs) |
| Basis labels STO-3G, ANO-S-MB, ANO-S-VDZ | tutorial examples (`basis = STO-3G`, `basis=ANO-S-MB`, `Basis=ANO-S-VDZ`) | Tut. §3.2.1, §3.2.2 |
| Basis label ANO-L-VTZP | "Atom_label.Basis_label (for example ANO-L-VTZP)" | Tut. §3.3.3 keyword list |
| Basis label ANO-R1 | `Basis = ANO-R1` | Tutorial "Your first CASSCF calculation" |
| Symmetry off | `Group = C1` (NOSYM "same as E, or C1") | UG §4.2.20.1.2.2 (GROUP) |
| Cholesky/RI | `RICD` | UG §4.2.20 (RICD keyword); first-CASSCF tutorial ("recommended always to use it") |
| Cholesky threshold | `CDTHreshold = 1.0E-07` after RICD — "Threshold for on-the-fly generation of aCD or acCD auxiliary basis sets (default 1.0d-4)"; tutorial writes the abbreviated form `CDTH=1.0E-7` together with RICD | UG §4.2.20 (CDTHreshold); Tut. §3.3.9 (NEVPT2) |
| Basis labels cc-pVDZ/VTZP/VQZP, aug-cc-pVDZ/VTZP | segmented sets in the basis library: "STO-3G, 3-21G 4-31G, 6-31G, 6-31G*, 6-31G**, cc-pVXZ (X=D,T,Q), and aug-cc-pVXZ (X=D,T)"; `basis=cc-pVTZ` used verbatim | UG §4.2.59 (basis library); Tut. §3.3.9 |
| Basis labels 3-21G, 4-31G, 6-31G, 6-31G** | same segmented-set listing | UG §4.2.59 |
| PCM solvent | `RF-Input` / `PCM-model` / `SOLVent = water` / `End of RF-Input` — the RF-Input block is compulsory for a reaction field, PCM-model selects PCM, SOLVent takes a name from the implemented-solvent table (21 solvents: water … heptane; the xenon/krypton/argon entries are not offered) | UG §4.2.20.1.5 |
| Spin-orbit integrals | `AMFI` — "explicitly requests atomic mean-field integrals for subsequent spin–orbit calculations" (default for ANO-RCC/ANO-DK3; requested explicitly so any basis works). Emitted only together with the RASSI option | UG §4.2.20.1.6 |
| Default basis if omitted | ANO-S-MB (generator always emits Basis) | UG §4.2.20.1.2.2 |

### &SEWARD

| Item | Emitted form | Source |
|---|---|---|
| Module header, no keywords | `&SEWARD` | All manual examples |

### &SCF (Users Guide §4.2.51; Tutorials §3.3.5)

| Item | Emitted form | Source |
|---|---|---|
| Charge | `Charge = 0` ("set the number of electrons … net charge"; default 0) | UG §4.2.51.4.1 (CHARge) |
| Spin (restricted) | keyword exists: "SPIN — alternative way of specifying the electronic spin … multiplicity (2S+1)" | UG §4.2.51.4.1 (SPIN). Generator instead uses UHF+ZSpin for open shells (below) |
| UHF | `UHF` ("To do a UHF calculation, the keyword UHF must be specified") | Tut. §3.3.5; UG §4.2.51.4.1 |
| Open-shell spin | `ZSpin = <multiplicity-1>` ("difference between alpha and beta electrons"; example `&SCF; UHF; ZSPIN=3`) | UG §4.2.51.4.1 (ZSPIN) and input examples |
| DFT switch | `KSDFT = B3LYP` ("keyword KSDFT followed … by the name of the functional") | Tut. §3.3.5; UG §4.2.51.4.1 (KSDFT) |
| Functional list | B3LYP, B3LYP5, PBE, PBE0, BLYP, BPBE, M06, M062X, M06L, M06HF, SVWN, TLYP (subset offered) | UG §4.2.51.4.2.1 "DFT functionals" (full native list) and Tut. §3.3.5 list |

### &RASSCF (Users Guide §4.2.47; Tutorials §3.3.7)

| Item | Emitted form | Source |
|---|---|---|
| Charge | `Charge = 0` — with group C1 and no INACTIVE keyword the inactive count is derived from Charge + nActEl; when INACTIVE is given it is consistent with the same total (Tut. §3.3.7 example combines Charge-free Spin/nActEl/Inactive/Ras1/Ras2/Ras3) | UG §4.2.47 (CHARge) |
| Spin | `Spin = 1` (multiplicity) | Tut. §3.3.7 example (`Spin= 3`); UG §4.2.47 |
| Active electrons | `nActEl = 8` — single-number form: "If only one number is given, the maximum number of holes in RAS1 and of electrons in RAS3 are both set to zero" → CASSCF | UG §4.2.47 (NACTel) |
| Active electrons, RAS form | `nActEl = 8 1 1` — three numbers: active electrons, max holes in RAS1, max electrons in RAS3 (example `Nactel= 8 1 1`) | UG §4.2.47 (NACTel); Tut. §3.3.7 |
| Inactive orbitals | `Inactive = 1` — counts are per symmetry; group is C1, so a single number (example `Inactive= 1`) | UG §4.2.47; Tut. §3.3.7 |
| RAS1 / RAS3 orbitals | `Ras1 = 1`, `Ras3 = 1` — per-symmetry counts, single numbers under C1 (example `Ras1= 1; Ras2= 6; Ras3= 1`) | UG §4.2.47; Tut. §3.3.7 |
| Active orbitals | `RAS2 = 6` (all occupations allowed → CAS space) | Tut. §3.3.7; UG §4.2.47 |
| Single root | `CIRoot = 1 1; 1` — "Default values are NROOTS = LROOTS = IROOT = 1 … the same as the input CIRoot= 1 1; 1" | UG §4.2.47 (CIROot) |
| State average | `CIRoot = n n 1` — "STAVerage = n is equivalent to CIROot = n n 1" (n lowest roots, equal weights) | UG §4.2.47 (STAVerage/CIROot) |
| Root to follow | `RLXRoot = 1` — "Specifies which root to be relaxed in a geometry optimization of a state average wave function". Written for OPT and FREQ with more than one CI root, because OpenMolcas otherwise follows the highest root; &CASPT2 takes it over ("Defaults to the highest root or root defined by the same keyword in the RASSCF module") | UG §4.2.47 (RLXRoot); UG §4.2.3 (RLXRoot) |

### &MBPT2 (MP2) (Users Guide §4.2.31; Tutorials §3.3.6 / MBPT2)

| Item | Emitted form | Source |
|---|---|---|
| Module header, no compulsory keywords | `&MBPT2` after an &SCF reference ("No compulsory keywords are required for MBPT2") | UG §4.2.31.4 |
| Closed shells only | multiplicity > 1 or UHF is refused: MBPT2 is for a "closed-shell Hartree–Fock reference wave function", and gives a wrong energy instead of an error for a UHF one | UG §4.2.31 (Description) |
| Frozen core | `FREEze = 2` — one integer, the total number of frozen occupied orbitals (the per-symmetry FROZen/DELEted forms are not offered). Without the keyword the non-valence orbitals are frozen, so an all-electron run writes `FREEze = 0` | UG §4.2.31.4.1 |

### &CASPT2 (Users Guide §4.2.3; Tutorials §3.3.8)

Emitted directly after the &RASSCF when the CASPT2 option is on.

| Item | Emitted form | Source |
|---|---|---|
| Module header | `&CASPT2` | UG §4.2.3 |
| Multi-state | `MULTistate = 3 1 2 3` — number of states followed by the root list (example `Multistate= 1 1`); mutually exclusive with the XMS/RMS variants, which are not offered | UG §4.2.3 (MULTistate); Tut. §3.3.8 |
| IPEA shift | `IPEAshift = 0.3` — written only when changed; 0.25 is the manual default | UG §4.2.3 (IPEAshift) |
| Imaginary shift | `IMAGinary = 0.2` — one of the mutually exclusive intruder-state tools (SHIFT/SIG1/SIG2 are not offered) | UG §4.2.3 (IMAGinary) |
| Reaction field | `RFPErt` — include the GATEWAY reaction field as a perturbation; written automatically when a PCM solvent is set | UG §4.2.3 (RFPErt) |

### &RASSI spin-orbit (Tutorials §3.3.10)

Emitted after a single-point &RASSCF when the spin-orbit option is on
(GATEWAY then also carries `AMFI`, above). Only the single-JOBIPH form
is generated: one RASSCF run, all of its CI roots.

| Item | Emitted form | Source |
|---|---|---|
| Module header | `&RASSI` | Tut. §3.3.10 |
| JOBIPH contents | `NROFjobiph = 1 2; 1 2` — number of JOBIPH files, roots per file, then the root lists (sample `NROFjobiph= 2 1 1; 1; 1`) | Tut. §3.3.10 |
| Spin-orbit | `Spinorbit` then `Ejob` (the spin-orbit sample input) | Tut. §3.3.10 |

### Geometry optimization (Tutorials §3.2.2)

| Item | Emitted form | Source |
|---|---|---|
| Loop | `>>> Do While` … `>>> EndDo` around &SEWARD / &SCF (or &RASSCF) / &SLAPAF; &GATEWAY stays outside the loop | Tut. §3.2.2 examples; UG §4.2.54 example (`> DoWhile`) |
| Optimizer | `&SLAPAF` with no keywords ("There are no compulsory keywords") | UG §4.2.54.4 |
| TS search | `TS` (mode-following) or `FindTS` written after `&SLAPAF` inside the loop; both are listed SLAPAF basic keywords. Note: the manual's FindTS route pairs with GATEWAY Constraints/TSConstraints, which this generator does not emit — `TS` is the self-contained route. As written, a FindTS run stops after the first geometry; the dialog says that the constraints have to be added by hand | Tut. §3.2.2 / §3.3.17 (SLAPAF keywords) |

### Frequencies (Tutorials §3.2.2)

| Item | Emitted form | Source |
|---|---|---|
| Hessian + frequencies | `&MCKINLEY` with no keywords, after the SCF/RASSCF step: "Molcas simply requires input for the MCKINLEY program to perform the entire calculation by using keywords Perturbation and Hessian, while program MCLR will be called automatically but requires no input"; the worked example emits a bare `&MCKINLEY` | Tut. §3.2.2 (optimization + Hessian example) |

HF and RASSCF frequencies with a PCM solvent are refused: in OpenMolcas
23.10 the solvent part is missing in the analytic Hessian, and the run
ends normally with meaningless frequencies (water HF/STO-3G). DFT with
PCM is not affected. Newer versions were not tried.

Note on the originally planned "&ALASKA + &MCLR" frequency route:
the manual does **not** prescribe explicit &ALASKA/&MCLR blocks for a
frequency calculation. ALASKA computes gradients (and is invoked by
SLAPAF internally); MCLR is called automatically by MCKINLEY. The
generator therefore emits the manual's route (&MCKINLEY) only.

Note on numerical frequencies: &MCKINLEY (UG §4.2.32) has optional
keywords (ONEOnly, CUTOff, SHOWHessian, PERTurbation, NOMClr,
VERBose) but **no "numerical" keyword** — for methods without analytic
Hessians, numerical differentiation is automatic ("in the case of
numerical differentiation only symmetry allowed displacements will be
computed"). There is therefore no separate numerical-frequency route
to offer; the bare &MCKINLEY covers analytic and numerical cases.

## Minimal examples (generated, golden-tested)

HF single point (water, ANO-RCC-VDZP):

```
&GATEWAY
 Title = OpenMolcas calculation
 Coord
 3

 O 0.000000 0.000000 0.000000
 H 0.758602 0.000000 0.504284
 H 0.758602 0.000000 -0.504284
 Basis = ANO-RCC-VDZP
 Group = C1
&SEWARD
&SCF
 Charge = 0
```

DFT geometry optimization: same &GATEWAY, then

```
>>> Do While
&SEWARD
&SCF
 Charge = 0
 KSDFT = B3LYP
&SLAPAF
>>> EndDo
```

## Excluded / unverified

| Item | Reason |
|---|---|
| **TPSSh** (and TPSS) as a KSDFT keyword | Not in the manual's native functional list (UG §4.2.51.4.2.1 / Tut. §3.3.5). Libxc names are accepted in general per UG §4.2.51.4.1, but the specific Libxc spelling for TPSSh was not verified in the manual, so it is not emitted. The generator rejects it. |
| def2-SVP / def2-TZVP basis labels | Not verified in the manual pages consulted; not offered. |
| ANO-L sizes other than VTZP (VDZ/VDZP/VQZP) | The manual's shorthand scheme implies them, but only ANO-L-VTZP was confirmed as a concrete label; the others are not offered as presets (free-text basis entry still passes through). |
| ANO-RCC-MB and other ANO variants | Not individually confirmed in the basis-library pages consulted; not offered. |
| Multi-manifold spin-orbit RASSI (several RASSCF runs at different spins/symmetries, JOBIPH files copied with EMIL `>>> COPY`, Advanced Examples §5.1.7) | Verified as a route, but it is a multi-calculation workflow, not a single input chain; only the single-JOBIPH form is generated. |
| CASPT2 XMS/RMS variants (XMULtistate/RMULtistate), SHIFt/SIG1/SIG2, FROZen/DELEted per symmetry, MAXIter/CONVergence, NEVPt2-inside-CASPT2 | Documented (UG §4.2.3) but beyond the famous basics offered; MS-CASPT2 + IPEA/IMAGinary cover the standard use. |
| RASSCF FROZEN, SYMMETRY ≠ 1, RASSCF reaction-field roots (RFROOT/NONEQ, UG §4.2.20.1.5.2) | Not offered; group stays C1 and the PCM default (equilibrium) applies. |
| Kirkwood (non-PCM) reaction field | Documented alternative in UG §4.2.20.1.5 (`Reaction field` + dielectric/cavity/lmax line), but PCM is the famous route and is the one offered. |
| GATEWAY Constraints / TSConstraints | Documented, but constraint definition needs per-atom input this generator does not model; the SLAPAF `TS` route works without them. |
| SEWARD `THRCholesky` (UG §4.2.52.1.4.1) | Documented Cholesky threshold on the SEWARD side; not emitted — the &SEWARD block stays bare and the GATEWAY `CDTHreshold` covers the threshold. |
| &MCKINLEY optional keywords (PERTurbation etc.) | Documented (UG §4.2.32) but unnecessary: Hessian is the default perturbation and numerical differentiation is automatic (see note above). |
| PCM solvents xenon / krypton / argon | In the manual's table (UG §4.2.20.1.5) but not offered in the dialog list; free selection is limited to the 21 condensed-phase solvents. |
| RASPT2 | Not offered; CASPT2 covers the famous second-order route. |
| Explicit &ALASKA / &MCLR blocks | Not the manual's prescribed frequency route (see note above). |
| Per-element / per-atom basis sets | BASIS supports comma lists in the manual, but the generator emits one global basis only. |

## Alignment with the non-Pro input generators

Per Hiro's instruction (2026-11-28), the plugin-facing conventions
were aligned with the existing **non-Pro** generators — references
read from the registry (plugins.json in HiroYokoyama/moleditpy-plugins)
and cloned read-only: the package repos **VASP** (0.11.0), **CP2K**
(0.12.0) and Quantum ESPRESSO input generators, plus the single-file
**Psi4 / NWChem / MOPAC** generators shipped inside the registry repo.

Aligned:

- **Form factor / module names**: package with `writer.py` (pure
  generator) and `main_dialog.py` (dialog), as in VASP/CP2K/QE
  (renamed from the Molden-Analyzer-style `generator.py` / `gui.py`).
  The pure-Python writer + tests architecture is unchanged.
- **Metadata**: added `PLUGIN_CATEGORY = "Export"`; `PLUGIN_TAGS`
  is exactly `["DFT", "Generator"]` (the uniform registry order for
  the quantum-chemistry input generators); `PLUGIN_DEPENDENCIES`
  is `["rdkit", "PySide6-Essentials"]` (also in pyproject).
- **Menu / entry points**: `initialize()` registers
  `context.add_export_action("OpenMolcas Input (.input)...", …)`
  (File → Export, like VASP/CP2K) instead of an Extensions menu path,
  and the module also exposes `run(main_window)` for the host's
  Plugins menu (manual 7.1), as both the package and single-file
  generators do.
- **Window handling**: `WINDOW_ID = "openmolcas_input_generator_dialog"`,
  existing-window raise via `context.get_window`, registration via
  `context.register_window`.
- **Molecule access**: the dialog receives a `get_molecule` callable;
  it reads `context.current_molecule` with the `mw.current_mol`
  fallback, exactly the sibling closure pattern.
- **Dialog**: title `f"{PLUGIN_NAME} v{PLUGIN_VERSION}"`, size
  940×720, MinMax window hints + size grip; constructor keyword
  arguments `(parent, persistent_settings, get_molecule,
  mark_modified, context)`; `read_settings()` / `apply_settings()`
  dict pattern; the shared `current_settings` dict in `__init__` is
  kept in sync on every preview refresh and persisted through
  `register_save_handler` / `register_load_handler` /
  `register_document_reset_handler`; a Copy button sits next to
  Save (VASP pattern).
- **README structure**: title + badges, "What it does", "Install",
  "Use" (with the File → Export path), "Command line",
  "Example output", "Tests", "Licence" — the sibling layout.

Deliberate differences kept:

- **Package, not single file**: Psi4/NWChem/MOPAC ship as one .py in
  the registry repo, but the repo-based non-Pro generators (VASP,
  CP2K, QE) are packages with the same release workflow this plugin
  uses; the package form stays.
- **Editable XYZ text box**: VASP/CP2K take their structure only from
  the editor or a CIF file. Molcas work (RASSCF setup, Coord files)
  benefits from paste-and-edit coordinates, so the dialog keeps an
  XYZ editor, prefilled from the current molecule.
- **Single-file save dialog**: VASP writes several fixed-name files
  into a chosen directory; a Molcas run is one file, so Save uses
  `getSaveFileName` with the default name `molcas.input` (the Psi4
  single-file flow is the closer analogue).
- **No Job Manager / cluster submit link**: VASP/CP2K ship a
  `cluster_link.py`; not part of this alignment pass and left for a
  later addition.
- **Extra metadata fields kept**: `PLUGIN_LICENSE` and
  `PLUGIN_SUPPORTED_PYTHON_VERSION` are not in the sibling field set
  but are read by this plugin's release tooling; harmless supersets.
- **`__main__.py` CLI kept** (`moleditpy -r openmolcas_input_generator
  generate …`): the registry's 5.3.2 one-name rule makes the CLI part
  of the plugin's surface.

## Risk note

The keywords were taken from the manual. The inline Coord block needs
the XYZ comment line: up to v0.1.2 it was missing, and OpenMolcas 23.10
stopped with "Error reading geometry" for every input. With an empty
comment line the same inputs run. The `RLXRoot` line of v0.1.3 was not
confirmed by a run.
