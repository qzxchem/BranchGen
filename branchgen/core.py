"""BranchGen core: template-based generation of TS1, TS2 and 7R structures for Cr(P,N) catalysts.

The target ligand is mapped onto the ligand of a DFT reference structure by maximum common
substructure (MCS). Mapped atoms (and their H atoms) take the reference coordinates and are
held fixed, as is the reaction core (Cr, the metallacycle and, in TS2, the inserting ethylene).
Only new substituent atoms are free: constrained RDKit embedding of several conformers ->
MMFF (mapped atoms fixed) -> GFN2-xTB (mapped atoms and core fixed) -> lowest xTB energy that
passes the quality checks. If the new groups clash with the skeleton, up to two further xTB
stages relax the ligand with fewer constraints.

    from branchgen.core import Reference, build
    ref = Reference("1a_TS1.xyz", SMILES_1A)
    out = build(target_smiles, ref, n_conf=6)   # dict: xyz, E_xtb, natoms_lig, n_free, fixed (0-based), ...

Atom order of the output: ligand atoms first (RDKit AddHs order), then the core atoms
(reference file order, Cr first).
"""
import os, shutil, subprocess, tempfile
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS
from rdkit.Geometry import Point3D

RCOV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07, "Cl": 1.02, "Cr": 1.39, "S": 1.05, "Si": 1.11}


def read_xyz(path):
    L = open(path).read().strip().splitlines(); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]
    return [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at])


def _bonds(sym, X, skip=()):
    D = np.linalg.norm(X[:, None] - X[None], axis=2); n = len(sym); adj = {i: set() for i in range(n)}
    for i in range(n):
        if i in skip: continue
        for j in range(i + 1, n):
            if j in skip: continue
            if D[i, j] < 1.3 * (RCOV[sym[i]] + RCOV[sym[j]]): adj[i].add(j); adj[j].add(i)
    return adj


def _component(adj, start):
    seen = {start}; stack = [start]
    while stack:
        i = stack.pop()
        for j in adj[i]:
            if j not in seen: seen.add(j); stack.append(j)
    return seen


def _generic(mol):
    """Element/connectivity-only graph (all single bonds, no aromaticity) for matching against a graph built from coordinates."""
    q = Chem.RWMol()
    for a in mol.GetAtoms():
        b = Chem.Atom(a.GetAtomicNum()); b.SetNoImplicit(True); q.AddAtom(b)
    for b in mol.GetBonds(): q.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    q = q.GetMol(); q.UpdatePropertyCache(strict=False); Chem.FastFindRings(q); return q


class Reference:
    """Reference structure: coordinates, mapping of ligand atoms to the reference SMILES, and core atoms."""

    def __init__(self, xyz_path, smiles):
        self.path = xyz_path; self.sym, self.X = read_xyz(xyz_path); cr = self.sym.index("Cr")
        adj = _bonds(self.sym, self.X, skip={cr}); p = min([i for i, s in enumerate(self.sym) if s == "P"], key=lambda i: np.linalg.norm(self.X[i] - self.X[cr]))
        lig = sorted(_component(adj, p)); self.core = [cr] + [i for i in range(len(self.sym)) if i != cr and i not in lig]
        self.mol = Chem.AddHs(Chem.MolFromSmiles(smiles)); self.noH = Chem.RemoveHs(self.mol)
        # build a ligand graph from the coordinates and match it to the heavy-atom skeleton of the SMILES
        heavy = [i for i in lig if self.sym[i] != "H"]; pos = {a: k for k, a in enumerate(heavy)}; g = Chem.RWMol()
        for i in heavy:
            a = Chem.Atom(self.sym[i]); a.SetNoImplicit(True); g.AddAtom(a)
        for i in heavy:
            for j in adj[i]:
                if j in pos and i < j: g.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)
        g = g.GetMol(); g.UpdatePropertyCache(strict=False); Chem.FastFindRings(g)
        m = g.GetSubstructMatch(_generic(self.noH))
        if not m or len(m) != len(heavy): raise ValueError(f"{xyz_path}: ligand does not match reference SMILES ({len(heavy)} heavy atoms in xyz, match {len(m)})")
        self.map = {q: heavy[k] for q, k in enumerate(m)}          # SMILES heavy-atom index -> xyz index
        for a in self.mol.GetAtoms():                              # map H atoms too (H atoms on the same heavy atom are paired arbitrarily)
            if a.GetAtomicNum() == 1: continue
            hs_q = [n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() == 1]; hs_x = [j for j in adj[self.map[a.GetIdx()]] if self.sym[j] == "H"]
            if len(hs_q) != len(hs_x): raise ValueError(f"{xyz_path}: H count mismatch on atom {a.GetIdx()}")
            for q, x in zip(hs_q, hs_x): self.map[q] = x
        if len(self.map) != len(lig): raise ValueError(f"{xyz_path}: {len(lig)} ligand atoms but {len(self.map)} mapped")


def _kabsch(A, B):
    """Rigidly align A onto B; return the transformation."""
    ca, cb = A.mean(0), B.mean(0); U, S, Vt = np.linalg.svd((A - ca).T @ (B - cb)); d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return lambda P: (P - ca) @ R.T + cb


def _xtb(xyz, fixed, charge=1, uhf=3, threads=4, dist=None):
    if shutil.which("xtb") is None: raise RuntimeError("xtb not in PATH")
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, "in.xyz"), "w").write(xyz); xc = "$fix\n atoms: " + ",".join(str(i + 1) for i in fixed) + "\n$end\n"
        if dist: xc += "$constrain\n force constant=1.0\n" + "".join(f" distance: {i + 1}, {j + 1}, {v:.4f}\n" for i, j, v in dist) + "$end\n"
        open(os.path.join(d, "xc"), "w").write(xc)
        env = dict(os.environ, OMP_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads), OMP_STACKSIZE="2G")
        r = subprocess.run(["xtb", "in.xyz", "--opt", "normal", "--gfn", "2", "--input", "xc", "--chrg", str(charge), "--uhf", str(uhf)], cwd=d, capture_output=True, text=True, env=env)
        f = os.path.join(d, "xtbopt.xyz")
        if r.returncode != 0 or not os.path.exists(f): return None, None
        t = open(f).read(); c = t.splitlines()[1]
        try: e = float(c.split("energy:")[1].split()[0])
        except Exception: e = None
        return t, e


RVDW = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "Cl": 1.75, "Cr": 2.00}
CHELATE = Chem.MolFromSmarts("[#15][NX3][CX3]=[NX2]")
CHELATE_ANY = Chem.MolFromSmarts("[#15]~[*]~[#6]=[#7]")   # P, bridge atom, C, imine N of the five-membered chelate


def clash_ratio(sym, X, new_atoms, tgt, nl):
    """Smallest d/(r_vdW,i + r_vdW,j) between new atoms and all other atoms (within the ligand only pairs more than three bonds apart; all ligand-core pairs)."""
    if not new_atoms: return 9.0
    topo = Chem.GetDistanceMatrix(tgt); best = 9.0
    for i in new_atoms:
        for j in range(len(sym)):
            if j == i or (j < nl and topo[i, j] <= 3): continue
            best = min(best, float(np.linalg.norm(X[i] - X[j])) / (RVDW[sym[i]] + RVDW[sym[j]]))
    return best


def intact(sym, X, tgt, nl):
    """Check that xTB has not changed the ligand bonding: every ligand bond is kept, no atoms overlap, and no ligand atom has bonded to Cr or the core. Returns a description of the problem ('' if intact)."""
    D = np.linalg.norm(X[:, None] - X[None], axis=2); n = len(sym); cr = nl
    for b in tgt.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if D[i, j] > 1.3 * (RCOV[sym[i]] + RCOV[sym[j]]): return f"bond {sym[i]}{i + 1}-{sym[j]}{j + 1} stretched to {D[i, j]:.2f}"
    if float(np.min(D + np.eye(n) * 9)) < 0.9: return "overlapping atoms"
    donors = {a.GetIdx() for a in tgt.GetAtoms() if a.GetSymbol() in ("P", "N")}
    for i in range(nl):
        if i in donors: continue
        if sym[i] == "H":
            if D[i, cr] < 1.75: return f"ligand H{i + 1} on Cr ({D[i, cr]:.2f})"
            for j in range(nl + 1, n):
                if sym[j] != "H" and D[i, j] < 1.5: return f"ligand H{i + 1} bonded to core {sym[j]}{j + 1} ({D[i, j]:.2f})"
        else:
            if D[i, cr] < 2.5: return f"ligand {sym[i]}{i + 1} on Cr ({D[i, cr]:.2f})"
            for j in range(nl + 1, n):
                if sym[j] != "H" and D[i, j] < 2.2: return f"ligand {sym[i]}{i + 1} too close to core {sym[j]}{j + 1} ({D[i, j]:.2f})"
    return ""


def _tors(p):
    b0, b1, b2 = p[1] - p[0], p[2] - p[1], p[3] - p[2]; n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
    return np.degrees(np.arctan2(np.dot(np.cross(n1, n2), b1 / np.linalg.norm(b1)), np.dot(n1, n2)))

def sat_rings(tgt):
    """Atom lists of saturated (all-sp3 carbon) six-membered rings in the ligand."""
    out = []
    for ring in tgt.GetRingInfo().AtomRings():
        if len(ring) != 6: continue
        if all(tgt.GetAtomWithIdx(i).GetAtomicNum() == 6 and tgt.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP3 for i in ring): out.append(list(ring))
    return out

def nonchair(X, rings):
    """Number of non-chair saturated six-membered rings (chair: all six ring dihedrals |tau| > 40 deg with
    alternating sign). Twist-boat rings lie ~5 kcal/mol above the chair and are not repaired by MMFF, xTB or DFT
    optimization, so they are removed at the generation stage."""
    bad = 0
    for ring in rings:
        t = np.array([_tors([X[ring[(k + j) % 6]] for j in range(4)]) for k in range(6)])
        if not (all(abs(t) > 40) and all(np.sign(t[k]) != np.sign(t[(k + 1) % 6]) for k in range(6))): bad += 1
    return bad

def fix_chairs(m, cid, rings, fixed):
    """RDKit embedding gives few chair cyclohexyl rings (~50% for cyclohexane, ~5% for PCy2). Each non-chair
    saturated six-membered ring is forced into a chair with MMFF dihedral restraints (+/-55 deg alternating, both ring
    flips tried), then relaxed without restraints; the lower-energy result is kept. Fixed atoms do not move.
    Returns the number of repaired rings."""
    conf = m.GetConformer(cid); X = conf.GetPositions(); props = AllChem.MMFFGetMoleculeProperties(m)
    if props is None: return 0
    n_fixed = 0
    for ring in rings:
        if nonchair(X, [ring]) == 0: continue
        best = None
        for sgn in (1, -1):
            mm = Chem.Mol(m); c2 = mm.GetConformer(cid)
            for i in range(m.GetNumAtoms()): c2.SetAtomPosition(i, Point3D(*map(float, X[i])))
            ff = AllChem.MMFFGetMoleculeForceField(mm, AllChem.MMFFGetMoleculeProperties(mm), confId=cid)
            for t in fixed: ff.AddFixedPoint(t)
            for k in range(6):
                a, b, c, d = [ring[(k + j) % 6] for j in range(4)]; tgt_t = sgn * 55.0 * (1 if k % 2 == 0 else -1)
                ff.MMFFAddTorsionConstraint(a, b, c, d, False, tgt_t - 5, tgt_t + 5, 200.0)
            ff.Minimize(maxIts=4000)
            ff2 = AllChem.MMFFGetMoleculeForceField(mm, AllChem.MMFFGetMoleculeProperties(mm), confId=cid)
            for t in fixed: ff2.AddFixedPoint(t)
            ff2.Minimize(maxIts=4000); e = ff2.CalcEnergy(); X2 = c2.GetPositions()
            if nonchair(X2, [ring]) == 0 and (best is None or e < best[0]): best = (e, X2)
        if best is not None:
            X = best[1]
            for i in range(m.GetNumAtoms()): conf.SetAtomPosition(i, Point3D(*map(float, X[i])))
            n_fixed += 1
    return n_fixed

def chirality_ok(sym, X, tgt, nl):
    """Whether stereocentres specified in the target SMILES keep their configuration in 3D."""
    want = {a.GetIdx(): a.GetChiralTag() for a in tgt.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    if not want: return True
    m = Chem.Mol(tgt); m.RemoveAllConformers(); conf = Chem.Conformer(nl)
    for i in range(nl): conf.SetAtomPosition(i, Point3D(*map(float, X[i])))
    m.AddConformer(conf, assignId=True)
    for a in m.GetAtoms(): a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignStereochemistryFrom3D(m)
    return all(m.GetAtomWithIdx(i).GetChiralTag() == t for i, t in want.items())


def _parse(xyz):
    L = xyz.strip().splitlines(); n = int(L[0]); at = [l.split() for l in L[2:2 + n]]; return [a[0] for a in at], np.array([[float(v) for v in a[1:4]] for a in at])


def mappings(ref, tgt_noH, max_maps=12):
    """Non-equivalent target -> reference heavy-atom mappings (symmetry-equivalent matches on the reference side give different geometries and are all enumerated; automorphisms of the target are counted once)."""
    res = rdFMCS.FindMCS([ref.noH, tgt_noH], atomCompare=rdFMCS.AtomCompare.CompareElements, bondCompare=rdFMCS.BondCompare.CompareOrderExact, ringMatchesRingOnly=True, completeRingsOnly=True, timeout=30)
    patt = Chem.MolFromSmarts(res.smartsString); tm = tgt_noH.GetSubstructMatch(patt); rank = list(Chem.CanonicalRankAtoms(tgt_noH, breakTies=False))
    out, seen = [], set()
    for rm in ref.noH.GetSubstructMatches(patt, uniquify=False, maxMatches=5000):
        key = tuple(sorted((rank[t], r) for t, r in zip(tm, rm)))
        if key in seen: continue
        seen.add(key); out.append(dict(zip(tm, rm)))
        if len(out) >= max_maps: break
    # Keep only mappings that place the target chelate (P, bridge, C, imine N) on the template chelate.
    # If the element-based MCS cannot do so (e.g. a P-C-C=N ligand on a P-N-C=N template), map the
    # four chelate atoms onto each other directly, irrespective of element.
    tc = tgt_noH.GetSubstructMatch(CHELATE_ANY); rc = ref.noH.GetSubstructMatch(CHELATE_ANY)
    if tc and rc:
        good = [m for m in out if m.get(tc[0]) == rc[0] and m.get(tc[3]) == rc[3]]
        if good: out = good
        else: return [dict(zip(tc, rc))], 4
    return out, res.numAtoms


def donors_bound(xyz, tgt, nl, max_p=2.8, max_n=2.5):
    """True if the chelate P and imine N of the ligand are still bound to Cr (Cr-P < max_p, Cr-N < max_n)."""
    s_, X_ = _parse(xyz); tc = Chem.RemoveHs(tgt).GetSubstructMatch(CHELATE_ANY)
    if not tc: return True
    cr = s_.index("Cr"); return np.linalg.norm(X_[tc[0]] - X_[cr]) < max_p and np.linalg.norm(X_[tc[3]] - X_[cr]) < max_n


def build(smiles, ref, n_conf=6, charge=1, uhf=3, threads=4, seed0=7, clash_tol=0.70, top_relax=4, per_mapping=False, n_alt=0, exclude=(), alt_rmsd=0.6, mol=None):
    tgt = Chem.AddHs(mol if mol is not None else Chem.MolFromSmiles(smiles)); tgt_noH = Chem.RemoveHs(tgt); nl = tgt.GetNumAtoms(); maps, n_mcs = mappings(ref, tgt_noH)
    core_sym = [ref.sym[i] for i in ref.core]; core_X = ref.X[ref.core]; cands = []
    for mi, hm in enumerate(maps):
        # extend the heavy-atom map to H: when a target atom has the same number of H as its reference atom and all its heavy neighbours are mapped, its H atoms take the reference coordinates
        full = dict(hm)
        for t, r in hm.items():
            ta, ra = tgt.GetAtomWithIdx(t), ref.mol.GetAtomWithIdx(r)
            th = [n.GetIdx() for n in ta.GetNeighbors() if n.GetAtomicNum() == 1]; rh = [n.GetIdx() for n in ra.GetNeighbors() if n.GetAtomicNum() == 1]
            t_heavy = [n.GetIdx() for n in ta.GetNeighbors() if n.GetAtomicNum() > 1]
            if len(th) == len(rh) and all(x in hm for x in t_heavy) and ta.GetDegree() == ra.GetDegree():
                for a, b in zip(th, rh): full[a] = b
        fixed_lig = sorted(full); target_pos = {t: ref.X[ref.map[r]] for t, r in full.items()}; free = [i for i in range(nl) if i not in full]
        nseed = n_conf if any(tgt.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in free) else (1 if not free else 2)
        rings_free = [r for r in sat_rings(tgt) if any(i in free for i in r)]
        for k in range(nseed):
            m = Chem.Mol(tgt); cmap = {t: Point3D(*map(float, target_pos[t])) for t in hm}
            cid = AllChem.EmbedMolecule(m, coordMap=cmap, randomSeed=seed0 + 101 * k + 13 * mi, useRandomCoords=True)
            if cid < 0: cid = AllChem.EmbedMolecule(m, randomSeed=seed0 + 101 * k + 13 * mi, useRandomCoords=True)
            if cid < 0: continue
            conf = m.GetConformer(cid); P = np.array(conf.GetPositions()); hv = sorted(hm)
            P = _kabsch(P[hv], np.array([target_pos[t] for t in hv]))(P)
            for t in fixed_lig: P[t] = target_pos[t]
            for i in range(nl): conf.SetAtomPosition(i, Point3D(*map(float, P[i])))
            if free:
                props = AllChem.MMFFGetMoleculeProperties(m); ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=cid) if props is not None else AllChem.UFFGetMoleculeForceField(m, confId=cid)
                for t in fixed_lig: ff.AddFixedPoint(t)
                ff.Minimize(maxIts=5000)
                if rings_free: fix_chairs(m, cid, rings_free, fixed_lig)
                P = np.array(conf.GetPositions())
                for t in fixed_lig: P[t] = target_pos[t]
            sym = [a.GetSymbol() for a in tgt.GetAtoms()] + core_sym; X = np.vstack([P, core_X])
            xyz = f"{len(sym)}\nmutated from {os.path.basename(ref.path)}\n" + "\n".join(f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}" for s, (x, y, z) in zip(sym, X)) + "\n"
            fixed = fixed_lig + list(range(nl, len(sym)))
            if free:
                opt, e = _xtb(xyz, fixed, charge, uhf, threads)
                if opt is None: continue
            else: opt, e = xyz, 0.0
            cands.append(dict(xyz=opt, E_xtb=e, mapping=mi, seed=k, n_free=len(free), n_free_heavy=sum(1 for i in free if tgt.GetAtomWithIdx(i).GetAtomicNum() > 1), fixed=fixed))
    if not cands: raise RuntimeError("no candidate structure")
    chel = list(tgt.GetSubstructMatch(CHELATE)); n_core = len(core_sym); fixed2 = sorted(set(chel) | set(range(nl, nl + n_core)))

    rings_all = sat_rings(tgt)
    for c in cands:
        s_, X_ = _parse(c["xyz"]); c["broken"] = intact(s_, X_, tgt, nl) or ("" if chirality_ok(s_, X_, tgt, nl) else "wrong configuration at a stereocentre")
        if not c["broken"] and not donors_bound(c["xyz"], tgt, nl): c["broken"] = "donor dissociated from Cr"
        if not c["broken"] and rings_all and nonchair(X_[:nl], rings_all): c["broken"] = f"non-chair saturated ring ({nonchair(X_[:nl], rings_all)})"
    n_broken = sum(1 for c in cands if c["broken"])

    def finish(group):
        """Group of candidates (one mapping or all) -> lowest xTB energy. If the new groups clash with the skeleton, the top_relax lowest candidates are relaxed in a second stage (only the reaction core and the P,N chelate fixed) and the lowest relaxed structure is kept."""
        good = sorted([c for c in group if not c["broken"]], key=lambda c: c["E_xtb"]); allc = sorted(group, key=lambda c: c["E_xtb"])
        pool = good or allc; best = dict(pool[0]); new_atoms = [i for i in range(nl) if i not in best["fixed"]]
        s0, X0 = _parse(best["xyz"]); c0 = clash_ratio(s0, X0, new_atoms, tgt, nl); best.update(clash_before=round(c0, 2), relaxed=False, clash_after=round(c0, 2), new_atoms=new_atoms, broken=best["broken"])

        def relax(fixed, dist=None):
            out = []
            for c in pool[:top_relax]:
                opt, e = _xtb(c["xyz"], fixed, charge, uhf, threads, dist=dist)
                if opt is None or e is None: continue
                s1, X1 = _parse(opt); brk = intact(s1, X1, tgt, nl) or (f"non-chair saturated ring ({nonchair(X1[:nl], rings_all)})" if rings_all and nonchair(X1[:nl], rings_all) else "")
                if not brk and not donors_bound(opt, tgt, nl): brk = "donor dissociated from Cr"
                out.append((e, opt, c, brk))
            ok = [t for t in out if not t[3]]
            return min(ok, key=lambda t: t[0]) if ok else (min(out, key=lambda t: t[0]) if out else None)

        def take(res, tag, fixed):
            e, opt, c, brk = res; s1, X1 = _parse(opt); na = [i for i in range(nl) if i not in c["fixed"]]
            b = dict(c); b.update(xyz=opt, E_xtb=e, clash_before=round(c0, 2), relaxed=tag, clash_after=round(clash_ratio(s1, X1, na, tgt, nl), 2), new_atoms=na, fixed=fixed, broken=brk,
                                  moved_common=round(float(np.sqrt(((X1[:nl] - _parse(c["xyz"])[1][:nl]) ** 2).sum(1).mean())), 2)); return b

        if c0 < clash_tol or best["broken"]:
            r2 = relax(fixed2)                                        # stage 2: core and chelate fixed, substituents relaxed
            if r2 is not None and (not r2[3] or best["broken"]): best = take(r2, True, fixed2)
        if best["clash_after"] < clash_tol or best["broken"]:
            # stage 3: only the core fixed; Cr-P and Cr-N harmonically restrained to the reference distances. GFN2 tends to pull ligand C-H toward the open site of Cr,
            # so new heavy atoms / H atoms that approach Cr are restrained step by step (heavy atoms 2.9 A, H 2.05 A), at most four iterations
            cr = nl; Xr = _parse(pool[0]["xyz"])[1]; fixed3 = list(range(nl, nl + n_core))
            dist = [(cr, chel[0], float(np.linalg.norm(Xr[cr] - Xr[chel[0]]))), (cr, chel[3], float(np.linalg.norm(Xr[cr] - Xr[chel[3]])))]
            dist += [(cr, i, 2.9) for i in new_atoms if tgt.GetAtomWithIdx(i).GetAtomicNum() > 1 and np.linalg.norm(Xr[cr] - Xr[i]) < 2.7]
            for _ in range(4):
                r3 = relax(fixed3, dist)
                if r3 is None: break
                cand = take(r3, "stage3", fixed3)
                if not cand["broken"] or best["broken"]: best = cand
                if not cand["broken"]: break
                s1, X1 = _parse(r3[1]); extra = [(cr, i, 2.05 if s1[i] == "H" else 2.9) for i in range(nl) if i not in chel and np.linalg.norm(X1[i] - X1[cr]) < (1.75 if s1[i] == "H" else 2.5) and not any(d[1] == i for d in dist)]
                if not extra: break
                dist += extra
        es = [c["E_xtb"] for c in group]
        best.update(natoms_lig=nl, n_mcs=n_mcs, n_mappings=len(maps), n_candidates=len(group), n_broken=sum(1 for c in group if c["broken"]), xtb_spread_kcal=round((max(es) - min(es)) * 627.509, 2) if len(es) > 1 else 0.0)
        return best

    if n_alt:
        # alternative conformers: intact stage-1 candidates clustered by the coordinates of new heavy atoms (directly comparable on the same reference skeleton); duplicates of excluded structures are dropped and the n_alt lowest are each taken through the relaxation stages
        good = sorted([c for c in cands if not c["broken"]], key=lambda c: c["E_xtb"]); picked = []
        def heavy_new(xyz, fixed): s_, X_ = _parse(xyz); return X_[[i for i in range(nl) if i not in fixed and s_[i] != "H"]]
        ex = [heavy_new(x, good[0]["fixed"]) for x in exclude] if good else []
        for c in good:
            P = heavy_new(c["xyz"], c["fixed"])
            if P.shape[0] == 0: break
            if any(P.shape == Q.shape and np.sqrt(((P - Q) ** 2).sum(1).mean()) < alt_rmsd for Q in ex + [heavy_new(q["xyz"], q["fixed"]) for q in picked]): continue
            picked.append(c)
            if len(picked) >= n_alt: break
        return [finish([c]) for c in picked]
    if per_mapping and len(maps) > 1: return [finish([c for c in cands if c["mapping"] == mi]) for mi in range(len(maps)) if any(c["mapping"] == mi for c in cands)]
    return finish(cands)
