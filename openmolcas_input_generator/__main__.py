"""Headless entry point: `moleditpy -r openmolcas_input_generator ...`.

Usage:
    generate FILE.xyz [--method HF|DFT|MP2|RASSCF] [--functional NAME]
                      [--basis NAME] [--job SP|OPT|FREQ]
                      [--charge N] [--multiplicity N] [--uhf] [--ricd]
                      [--cd-threshold F] [--solvent NAME]
                      [--mp2-freeze N] [--mp2-all-electron] [--ts TS|FindTS]
                      [--nactel N] [--ras2 N] [--ciroots N] [--rlxroot N]
                      [--inactive N] [--ras1 N] [--ras3 N]
                      [--ras1-holes N] [--ras3-electrons N]
                      [--caspt2] [--ipea F] [--imaginary F] [--multistate]
                      [--rassi-so]
                      [--title TEXT] [-o OUT.input]
"""

import argparse
import sys
from pathlib import Path

from .writer import MolcasSettings, generate_input, parse_xyz


def main(argv=None):
    parser = argparse.ArgumentParser(prog="openmolcas_input_generator")
    sub = parser.add_subparsers(dest="command", required=True)
    gen = sub.add_parser("generate", help="Generate a Molcas .input from XYZ")
    gen.add_argument("xyz")
    gen.add_argument("--method", default="HF")
    gen.add_argument("--functional", default="B3LYP")
    gen.add_argument("--basis", default="ANO-RCC-VDZP")
    gen.add_argument("--job", default="SP")
    gen.add_argument("--charge", type=int, default=0)
    gen.add_argument("--multiplicity", type=int, default=1)
    gen.add_argument("--uhf", action="store_true")
    gen.add_argument("--ricd", action="store_true")
    gen.add_argument("--cd-threshold", type=float, default=0.0)
    gen.add_argument("--solvent", default="")
    gen.add_argument("--mp2-freeze", type=int, default=0)
    gen.add_argument("--mp2-all-electron", action="store_true")
    gen.add_argument("--ts", default="", choices=["", "TS", "FindTS"])
    gen.add_argument("--nactel", type=int, default=0)
    gen.add_argument("--ras2", type=int, default=0)
    gen.add_argument("--ciroots", type=int, default=1)
    gen.add_argument("--rlxroot", type=int, default=1)
    gen.add_argument("--inactive", type=int, default=0)
    gen.add_argument("--ras1", type=int, default=0)
    gen.add_argument("--ras3", type=int, default=0)
    gen.add_argument("--ras1-holes", type=int, default=0)
    gen.add_argument("--ras3-electrons", type=int, default=0)
    gen.add_argument("--caspt2", action="store_true")
    gen.add_argument("--ipea", type=float, default=0.25)
    gen.add_argument("--imaginary", type=float, default=0.0)
    gen.add_argument("--multistate", action="store_true")
    gen.add_argument("--rassi-so", action="store_true")
    gen.add_argument("--title", default="OpenMolcas calculation")
    gen.add_argument("-o", "--output", default="")
    args = parser.parse_args(argv)

    atoms = parse_xyz(Path(args.xyz).read_text(encoding="utf-8"))
    settings = MolcasSettings(
        atoms=atoms,
        title=args.title,
        basis=args.basis,
        method=args.method,
        functional=args.functional,
        job=args.job,
        charge=args.charge,
        multiplicity=args.multiplicity,
        uhf=args.uhf,
        ricd=args.ricd,
        cd_threshold=args.cd_threshold,
        solvent=args.solvent,
        mp2_freeze=args.mp2_freeze,
        mp2_all_electron=args.mp2_all_electron,
        ts_keyword=args.ts,
        n_act_el=args.nactel,
        ras2=args.ras2,
        ci_roots=args.ciroots,
        relax_root=args.rlxroot,
        inactive=args.inactive,
        ras1_orbs=args.ras1,
        ras3_orbs=args.ras3,
        ras1_holes=args.ras1_holes,
        ras3_electrons=args.ras3_electrons,
        caspt2=args.caspt2,
        caspt2_ipea=args.ipea,
        caspt2_imag=args.imaginary,
        caspt2_multistate=args.multistate,
        rassi_so=args.rassi_so,
    )
    text = generate_input(settings)
    if args.output:
        Path(args.output).write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
