"""High-level interface: build TS1, TS2 and 7R for one ligand on the 1a templates and write xyz / Gaussian files."""
import os
from .core import Reference, build
from .gaussian import gaussian_input

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE_DIR = os.path.join(HERE, "templates")
# Ligand 1a of Kwon et al. (ACS Catal. 2018, 8, 1138): N-(2,6-Me2C6H3), C-(4-tBuC6H4), P(iPr)2 phosphinoamidine
REF_SMILES = "Cc1cccc(C)c1N=C(NP(C(C)C)C(C)C)c1ccc(C(C)(C)C)cc1"
TEMPLATES = {
    "TS1": "1a_TS1.xyz",   # beta-H transfer (1-hexene)
    "TS2": "1a_TS2.xyz",   # ethylene insertion (1-octene)
    "7R":  "1a_7R.xyz",    # chromacycloheptane intermediate
}


def generate(smiles, kinds=("TS1", "TS2", "7R"), outdir=None, name="ligand", n_conf=6, threads=4,
             template_dir=TEMPLATE_DIR, ref_smiles=REF_SMILES, write_gjf=True):
    """Build the requested structures for one ligand.

    Returns {kind: result dict from core.build}. If outdir is given, writes <name>_<kind>.xyz
    (and <name>_<kind>.gjf if write_gjf) for every structure that passes the quality checks.
    """
    results = {}
    for kind in kinds:
        ref = Reference(os.path.join(template_dir, TEMPLATES[kind]), ref_smiles)
        res = build(smiles, ref, n_conf=n_conf, threads=threads)
        results[kind] = res
        if outdir and not res.get("broken"):
            os.makedirs(outdir, exist_ok=True)
            xyz = res["xyz"].splitlines()
            note = f"GFN2-xTB E = {res['E_xtb']:.6f} Eh" if res.get("n_free") else "identical to template (no new atoms)"
            xyz[1] = f"{name} {kind} BranchGen {note}  SMILES {smiles}"
            xyz = "\n".join(xyz) + "\n"
            open(os.path.join(outdir, f"{name}_{kind}.xyz"), "w").write(xyz)
            if write_gjf:
                open(os.path.join(outdir, f"{name}_{kind}.gjf"), "w").write(gaussian_input(xyz, kind, f"{name}_{kind}"))
    return results
