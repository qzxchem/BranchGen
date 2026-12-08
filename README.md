# BranchGen

BranchGen builds the two selectivity-determining transition states and the branch-point intermediate of
Cr(P,N) ethylene oligomerization catalysts from a ligand SMILES string:

- **TS1**: β-H transfer in the chromacycloheptane (leads to 1-hexene)
- **TS2**: ethylene insertion into the chromacycloheptane (leads to 1-octene)
- **7R**: the chromacycloheptane intermediate from which both transition states branch

The reaction core (Cr and the metallacycle, plus the inserting ethylene in TS2) is taken from DFT templates
and held fixed. The ligand is mapped onto the template ligand by maximum common substructure (MCS).
Mapped atoms keep the template coordinates. New substituents are placed by constrained RDKit embedding and MMFF
pre-optimization, and the structure is then optimized with GFN2-xTB (charge +1, S = 3/2) with the core and
the mapped atoms fixed. Structures in which the ligand bonding has changed, a donor atom has left Cr, a
stereocentre has inverted or a saturated six-membered ring is not a chair are rejected. The lowest-energy
structure that passes these checks is returned.

If the element-based MCS does not place the P,N chelate of the ligand on that of the template, the four chelate
atoms (P, bridge atom, C, imine N) are mapped onto each other directly. For example, the P–C–C=N chelate of
MeN=CH–CH2PH2 is mapped onto the P–N–C=N chelate of the 1a template.

## Requirements

- Python ≥ 3.9 with RDKit and NumPy (`pip install -r requirements.txt`, or `conda install -c conda-forge rdkit numpy`)
- [xtb](https://github.com/grimme-lab/xtb) (tested with 6.7.1) on the `PATH`

## Usage

```bash
# one ligand: writes <name>_TS1/_TS2/_7R .xyz and Gaussian .gjf files
python -m branchgen "CC(C)c1cccc(C(C)C)c1N=C(NP(C(C)C)C(C)C)c1ccc(C(C)(C)C)cc1" --name A11 -o out

# batch mode: CSV with columns name,smiles
python -m branchgen -i examples/ligands.csv -o out

# only some structures, xyz only
python -m branchgen "C/N=C/CP" --kinds TS1 TS2 --no-gjf
```

From Python:

```python
from branchgen import generate
res = generate("C/N=C/CP", outdir="out", name="test")   # {"TS1": {...}, "TS2": {...}, "7R": {...}}
print(res["TS1"]["E_xtb"], res["TS1"]["broken"])        # broken == "" for an accepted structure
```

Atom order in the output: ligand atoms first (RDKit order, H atoms last), followed by the core atoms (Cr first).
A single structure typically takes a few seconds to about a minute on one workstation.

The Gaussian input contains a transition-state optimization with frequencies for TS1 and TS2 (a minimum
optimization for 7R) at the UM06L/6-31G(d,p) level with the LANL2DZ ECP on Cr (cationic quartet), following
Kwon et al. In the paper, each transition state was optimized in two steps: first with the bonds of the reacting
atoms frozen, then without constraints. The file generated here corresponds to the second step.

## Example

```bash
python examples/run_example.py
```

This builds TS1, TS2 and 7R for MeN=CH–CH2PH2 (SMILES `C/N=C/CP`), the test ligand discussed in the paper. It then
checks that TS1 reproduces the structure reported there (`examples/reference/`; heavy-atom RMSD 0.10 Å).
Expected output:

```
TS1  E_xtb = -36.423127 Eh  ok
TS2  E_xtb = -42.712381 Eh  ok
7R   E_xtb = -36.432871 Eh  ok
TS1: Cr-N = 2.15 A, Cr-P = 2.41 A
TS1 heavy-atom RMSD to the paper structure: 0.096 A
example passed
```

`examples/ligands.csv` contains this ligand, ligand 1a itself (returned unchanged from the templates) and the
library-A ligand A11 (Ar = 2,6-iPr2C6H3; ligand IDs as in the paper).

## Templates

`branchgen/templates/` contains the lowest-energy TS1, TS2 and chromacycloheptane (7R) structures of ligand 1a
(N-(2,6-dimethylphenyl), C-(4-tert-butylphenyl), P(iPr)2 phosphinoamidine) from Kwon et al. Other templates can be
used with `generate(..., template_dir=..., ref_smiles=...)`. A template is an xyz file containing Cr, the
metallacycle and the ligand, and `ref_smiles` is the SMILES string of its ligand.

## Citation

If you use BranchGen, please cite:

> [citation of the paper to be added]

The 1a templates are from: D.-H. Kwon, J. T. Fuller III, U. J. Kilgore, O. L. Sydora, S. M. Bischof, D. H. Ess,
*ACS Catal.* **2018**, *8*, 1138–1142.

## License

MIT (see `LICENSE`).
