"""Test example from the paper: MeN=CH-CH2PH2 (SMILES C/N=C/CP) on the templates of ligand 1a.

    python examples/run_example.py

Builds TS1, TS2 and 7R, writes them to examples/output/, and checks that the TS1 structure
reproduces the one reported in the paper (heavy-atom RMSD, same atom order and frame).
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from branchgen import generate
from branchgen.core import read_xyz

OUT = os.path.join(HERE, "output")
res = generate("C/N=C/CP", outdir=OUT, name="MeN_CH_CH2PH2")
for kind, r in res.items():
    print(f"{kind:3s}  E_xtb = {r['E_xtb']:.6f} Eh  {'ok' if not r['broken'] else 'REJECTED: ' + r['broken']}")

s, X = read_xyz(os.path.join(OUT, "MeN_CH_CH2PH2_TS1.xyz"))
s0, X0 = read_xyz(os.path.join(HERE, "reference", "MeN_CH_CH2PH2_TS1.xyz"))
assert s == s0, "atom order differs from the reference"
heavy = [i for i, a in enumerate(s) if a != "H"]
rmsd = float(np.sqrt(((X[heavy] - X0[heavy]) ** 2).sum(1).mean()))
cr = s.index("Cr")
print(f"TS1: Cr-N = {np.linalg.norm(X[1] - X[cr]):.2f} A, Cr-P = {np.linalg.norm(X[4] - X[cr]):.2f} A")
print(f"TS1 heavy-atom RMSD to the paper structure: {rmsd:.3f} A")
assert rmsd < 0.3, "TS1 does not reproduce the reference structure"
print("example passed")
