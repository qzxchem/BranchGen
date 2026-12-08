"""Command line: python -m branchgen "SMILES" [-o outdir] [--name NAME] [--kinds TS1 TS2 7R]
Batch mode:   python -m branchgen -i ligands.csv  (columns: name,smiles)"""
import argparse, csv, sys, time
from .generate import generate


def main(argv=None):
    ap = argparse.ArgumentParser(prog="branchgen", description="Build TS1, TS2 and 7R of Cr(P,N) catalysts from a ligand SMILES.")
    ap.add_argument("smiles", nargs="?", help="ligand SMILES (free ligand, P,N chelate with an imine N)")
    ap.add_argument("-i", "--input", help="CSV file with columns name,smiles (batch mode)")
    ap.add_argument("-o", "--outdir", default="branchgen_out")
    ap.add_argument("--name", default="ligand")
    ap.add_argument("--kinds", nargs="+", default=["TS1", "TS2", "7R"], choices=["TS1", "TS2", "7R"])
    ap.add_argument("--n-conf", type=int, default=6, help="embedded conformers per MCS mapping (default 6)")
    ap.add_argument("--threads", type=int, default=4, help="OpenMP threads for xtb")
    ap.add_argument("--no-gjf", action="store_true", help="write only .xyz files")
    a = ap.parse_args(argv)
    if not a.smiles and not a.input:
        ap.error("give a SMILES string or --input")
    jobs = [(r["name"], r["smiles"]) for r in csv.DictReader(open(a.input))] if a.input else [(a.name, a.smiles)]
    fail = 0
    for name, smi in jobs:
        t = time.time()
        try:
            res = generate(smi, kinds=a.kinds, outdir=a.outdir, name=name, n_conf=a.n_conf, threads=a.threads, write_gjf=not a.no_gjf)
            for kind, r in res.items():
                status = "ok" if not r.get("broken") else f"REJECTED ({r['broken']})"
                fail += bool(r.get("broken"))
                energy = f"E_xtb = {r['E_xtb']:.6f} Eh" if r.get("n_free") else "identical to template"
                print(f"{name:12s} {kind:3s} {energy}  {status}")
        except Exception as e:
            fail += 1
            print(f"{name:12s} FAILED: {type(e).__name__}: {e}")
        print(f"{name:12s} done in {time.time() - t:.1f} s", flush=True)
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
