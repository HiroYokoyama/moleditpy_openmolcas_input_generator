# MoleditPy OpenMolcas Input Generator

[![Tests](https://github.com/HiroYokoyama/moleditpy_openmolcas_input_generator/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_openmolcas_input_generator/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_openmolcas_input_generator?label=version)](https://github.com/HiroYokoyama/moleditpy_openmolcas_input_generator/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_openmolcas_input_generator/total)](https://github.com/HiroYokoyama/moleditpy_openmolcas_input_generator/releases)

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor) plugin that
writes **[OpenMolcas](https://gitlab.com/Molcas/OpenMolcas) input files (`.input`)** from the molecule in the editor,
with a live preview before you save.

Every keyword the plugin emits was verified against the official
OpenMolcas manual (Molcas Manual 26.10) — see
[design.md](design.md) for the verified keyword table, sources, and
what was deliberately left out as unverified (for example, TPSSh is
not in the manual's native KSDFT functional list, so it is not
offered).

## What it does

One `.input` file with the standard module chain:

| Job | Modules |
|---|---|
| Single point | `&GATEWAY` → `&SEWARD` → `&SCF` / `&RASSCF` (+ `&MBPT2` for MP2, `&CASPT2` / `&RASSI` after RASSCF) |
| Optimization | `&GATEWAY`, then a `>>> Do While` loop over `&SEWARD` → wavefunction → `&SLAPAF` |
| Frequencies | single point, then `&MCKINLEY` (MCLR runs automatically) |

- Coordinates inline in `&GATEWAY` (XYZ style), symmetry forced to C1
- Basis presets: ANO-RCC-VDZP/VTZP/VDZ/VQZP, ANO-S-MB/VDZ/VDZP,
  ANO-L-VTZP, ANO-R1, cc-pVDZ/VTZP/VQZP, aug-cc-pVDZ/VTZP, STO-3G,
  3-21G, 4-31G, 6-31G, 6-31G*, 6-31G** (free text also accepted)
- DFT functionals (native KSDFT list): B3LYP, B3LYP5, PBE, PBE0, BLYP,
  BPBE, M06, M062X, M06L, M06HF, SVWN, TLYP
- Open shells via UHF + ZSpin; optional RICD (Cholesky) with an
  optional CD threshold
- PCM solvent via the GATEWAY reaction-field input (the manual's 21
  implemented solvents)
- MP2 (closed shells only, as in OpenMolcas) with an optional frozen-core count (`FREEze`)
- CASSCF/RASSCF: charge, spin, active electrons (nActEl, one- or
  three-number form), RAS1/RAS2/RAS3 and INACTIVE counts, CI roots
  (single root or equal-weight state average); in a state average, the
  root that an optimization or frequency job follows (`RLXRoot`)
- CASPT2 after RASSCF: single-state or MS-CASPT2, IPEA and imaginary
  shifts, reaction-field perturbation in solvent
- Spin-orbit RASSI over the roots of one RASSCF (single point;
  `AMFI` requested in GATEWAY)
- Transition-state search in optimizations (`&SLAPAF` `TS` / `FindTS`)

## Install

Plugin Manager → install from the MoleditPy plugin registry, or drop
the `openmolcas_input_generator` folder into your MoleditPy plugins
directory.

## Use

**File → Export → OpenMolcas Input (.input)...**

The dialog starts from the current molecule (coordinates, formal
charge, and multiplicity from its radical electrons), shows a live preview of the `.input` file, and saves it as
`molcas.input` by default. Settings are remembered with the project.

## Command line

```bash
moleditpy -r openmolcas_input_generator generate water.xyz --method DFT --job OPT
```

## Example output (water, DFT/B3LYP optimization)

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
>>> Do While
&SEWARD
&SCF
 Charge = 0
 KSDFT = B3LYP
&SLAPAF
>>> EndDo
```

## Tests

```bash
python -m pytest tests/
```

## Licence

LGPL-3.0-or-later. See `LICENSE`, `COPYING` and `LICENSING.md`.
OpenMolcas itself is not distributed with this plugin.
