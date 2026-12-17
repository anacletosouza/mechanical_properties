#!/usr/bin/env python3
"""
swap_homolog -- replace a solute in an assembled system with a homologue.

Part of Mec_Property.  Pairs with glycotransfer: that tool builds a target
topology and coordinates from a parameterised reference, this one drops the
target into the reference's box, membrane and solvent.

    glycotransfer --ref-itp PRO?.itp --ref-coords WT.gro \
                  --target-pdb target.pdb --map A=PROA B=PROB C=PROC \
                  --out-dir built/
    swap_homolog  --system solv_ions.gro --target built/target_glycosylated.gro \
                  --ref-top PRO?.itp --target-top built/toppar/PRO?.itp

General, not specific to one system:

  * **Any solute.**  What gets swapped is whatever the topologies cover --
    protein plus glycans, covalently bound lipids, cofactors, anything in the
    same [ moleculetype ].  With no topology given, the target file's own
    residue names define it.  No list of sugar or lipid names is hard-coded.
  * **Any numbering.**  Residues are paired by Needleman-Wunsch alignment
    (gt_topology.align_global), never by residue number, so the reference and
    the homologue may be numbered differently and differ in length.
  * **Any format.**  .gro or .pdb on either side.
  * **Any surroundings.**  Membrane, solvent and ions are carried over from
    the reference; --transfer selects which.
  * **Any box.**  The reference box is copied verbatim, all nine fields, so
    triclinic and hexagonal cells survive.
"""

from __future__ import annotations

import argparse
import math
import os
import sys
from collections import Counter
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

try:
    from scipy.spatial import cKDTree
except ImportError:  # pragma: no cover
    sys.exit("swap_homolog needs scipy (pip install scipy).")

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import gt_geometry as G   # noqa: E402
import gt_topology as T   # noqa: E402

__version__ = "1.3.0"

DEFAULT_WATER = "SOL,TIP3,TIP4,TIP3P,HOH,WAT,SPC,SPCE,T3P"
DEFAULT_IONS = ("NA,CL,K,MG,CA,ZN,SOD,CLA,POT,CAL,CES,RUB,LIT,"
                "NA+,CL-,K+,IB+,MG2,ZN2")

#: Formal charges, the fallback when no topology is supplied.  The run checks
#: this against the reference and warns when it does not come out neutral,
#: which is the signal that a charged residue is missing from it.
FORMAL_CHARGE: Dict[str, int] = {
    "ARG": +1, "LYS": +1, "ASP": -1, "GLU": -1, "HSP": +1, "HIP": +1,
    "NA": +1, "K": +1, "SOD": +1, "POT": +1, "LIT": +1, "CES": +1, "RUB": +1,
    "CL": -1, "CLA": -1, "MG": +2, "CA": +2, "CAL": +2, "ZN": +2, "MG2": +2,
    "POPS": -1, "POPI": -1, "POPA": -1, "POPG": -1, "DOPS": -1, "DOPG": -1,
    "POPI1": -1, "SAPI": -1, "CARD": -2,
    "ANE5AC": -1, "ANE5A": -1, "ANE5": -1, "SIA": -1,
}


class _A:
    """Minimal atom record, shaped for gt_geometry.write_gro."""

    __slots__ = ("resnr", "resname", "aname")

    def __init__(self, resnr: int, resname: str, aname: str):
        self.resnr = resnr
        self.resname = resname
        self.aname = aname


# --------------------------------------------------------------------------
# structure input: .gro or .pdb, both to the same shape
# --------------------------------------------------------------------------
def _cryst1_to_box(a: float, b: float, c: float,
                   al: float, be: float, ga: float) -> np.ndarray:
    """CRYST1 cell (angstrom, degrees) -> GROMACS box line (nm, 9 fields)."""
    al, be, ga = (math.radians(x) for x in (al, be, ga))
    v1 = np.array([a, 0.0, 0.0])
    v2 = np.array([b * math.cos(ga), b * math.sin(ga), 0.0])
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    cz2 = c * c - cx * cx - cy * cy
    v3 = np.array([cx, cy, math.sqrt(max(cz2, 0.0))])
    v1, v2, v3 = v1 / 10.0, v2 / 10.0, v3 / 10.0      # angstrom -> nm
    return np.array([v1[0], v2[1], v3[2],
                     v1[1], v1[2], v2[0], v2[2], v3[0], v3[1]])


def read_pdb_frame(path: str) -> "G.Frame":
    """Read a PDB into the same parallel-array shape as gt_geometry.read_gro.

    Kept flat and in file order, because the swap keys on atom order; altlocs
    other than the first are dropped.
    """
    rn, rnm, an, xyz, ch = [], [], [], [], []
    box = None
    for line in open(path):
        if line.startswith("CRYST1"):
            try:
                box = _cryst1_to_box(*(float(line[i:j]) for i, j in
                                       ((6, 15), (15, 24), (24, 33),
                                        (33, 40), (40, 47), (47, 54))))
            except ValueError:
                box = None
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        rn.append(int(line[22:26]))
        rnm.append(line[17:20].strip())
        an.append(line[12:16].strip())
        xyz.append((float(line[30:38]) / 10.0,
                    float(line[38:46]) / 10.0,
                    float(line[46:54]) / 10.0))
        ch.append(line[21])
    if not rn:
        sys.exit("No ATOM/HETATM records in %s" % path)
    return G.Frame(np.array(rn, np.int32), np.array(rnm, object),
                   np.array(an, object), np.array(xyz, np.float64),
                   box, np.array(ch, object))


def load_structure(path: str) -> "G.Frame":
    ext = os.path.splitext(path)[1].lower()
    if ext == ".gro":
        return G.read_gro(path)
    if ext in (".pdb", ".ent"):
        return read_pdb_frame(path)
    sys.exit("Unsupported structure format %r (use .gro or .pdb)" % ext)


# --------------------------------------------------------------------------
# residue bookkeeping
# --------------------------------------------------------------------------
def residue_blocks(resnum, resname, chain=None) -> List[Tuple[int, int]]:
    n = len(resnum)
    if n == 0:
        return []
    blocks, start = [], 0
    for i in range(1, n + 1):
        if i == n:
            blocks.append((start, i))
            break
        same = (resnum[i] == resnum[i - 1] and resname[i] == resname[i - 1]
                and (chain is None or chain[i] == chain[i - 1]))
        if not same:
            blocks.append((start, i))
            start = i
    return blocks


def split_chains(frame, blocks, idxs, bounds=None) -> List[List[int]]:
    """Group residue blocks into chains.

    Three ways, most reliable first: the atom ranges of the supplied
    moleculetypes (`bounds`), which is exact; the chain identifier, when the
    file carries one (PDB); otherwise a restart in the residue numbering,
    which is the .gro convention but fails on a file numbered straight
    through -- hence the preference for the first two.
    """
    chains: List[List[int]] = []
    if bounds:
        edges = list(bounds)
        for lo, hi in edges:
            grp = [bi for bi in idxs if lo <= blocks[bi][0] < hi]
            if grp:
                chains.append(grp)
        return chains
    cur: List[int] = []
    prev_num = prev_ch = None
    for bi in idxs:
        s = blocks[bi][0]
        num = int(frame.resnum[s])
        cid = None if frame.chain is None else frame.chain[s]
        brk = (cur and ((cid is not None and cid != prev_ch)
                        or (cid is None and prev_num is not None
                            and num < prev_num)))
        if brk:
            chains.append(cur)
            cur = []
        cur.append(bi)
        prev_num, prev_ch = num, cid
    if cur:
        chains.append(cur)
    return chains


def molecule_bounds(mols) -> List[Tuple[int, int]]:
    """Atom index ranges [lo, hi) of each moleculetype, in file order."""
    out, lo = [], 0
    for m in mols:
        hi = lo + len(m.atoms)
        out.append((lo, hi))
        lo = hi
    return out


def sequence_of(frame, blocks, idxs) -> Tuple[str, List[int]]:
    seq, used = [], []
    for bi in idxs:
        one = T.AA3TO1.get(str(frame.resname[blocks[bi][0]]))
        if one is not None:
            seq.append(one)
            used.append(bi)
    return "".join(seq), used


def ca_of_block(frame, blocks, bi) -> Optional[np.ndarray]:
    s, e = blocks[bi]
    for i in range(s, e):
        if frame.aname[i] == "CA":
            return frame.xyz[i]
    return None


# --------------------------------------------------------------------------
# superposition
# --------------------------------------------------------------------------
def weighted_kabsch(P, Q, w=None):
    """Rigid transform taking P onto Q as x -> xR + t.

    Same convention as gt_geometry.kabsch, which this reduces to exactly for
    uniform weights; the weights let the transmembrane span dominate the fit.
    """
    if w is None:
        return G.kabsch(P, Q)
    w = np.asarray(w, float)
    w = w / w.sum()
    pc = (P * w[:, None]).sum(0)
    qc = (Q * w[:, None]).sum(0)
    H = ((P - pc) * w[:, None]).T @ (Q - qc)
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = (Vt.T @ np.diag([1.0, 1.0, d]) @ U.T).T
    t = qc - pc @ R
    rmsd = float(np.sqrt((w * np.sum((P @ R + t - Q) ** 2, axis=1)).sum()))
    return R, t, rmsd


# --------------------------------------------------------------------------
# topology
# --------------------------------------------------------------------------
def topology_atoms(paths: Sequence[str]):
    """All [ moleculetype ] blocks of the given files, in order."""
    mols = []
    for p in paths:
        mols.extend(T.parse_itp(p))
    return mols


def solute_span_from_topology(frame, mols, label: str) -> int:
    """How many leading atoms of `frame` the topologies cover.

    Follows glycotransfer's convention: the solute is the leading run of
    atoms matching the moleculetypes atom for atom.  This is what makes a
    covalently bound lipid or cofactor part of the solute automatically --
    membership comes from the topology, not from a name list.
    """
    n = sum(len(m.atoms) for m in mols)
    if n > len(frame.xyz):
        sys.exit("%s topologies cover %d atoms but the structure has %d."
                 % (label, n, len(frame.xyz)))
    want = [a.aname for m in mols for a in m.atoms]
    bad = [i for i in range(n) if str(frame.aname[i]) != want[i][:5]
           and str(frame.aname[i]) != want[i]]
    if bad:
        i = bad[0]
        sys.exit("%s topology and structure disagree at atom %d "
                 "(topology %r, structure %r); %d atoms differ."
                 % (label, i + 1, want[i], str(frame.aname[i]), len(bad)))
    return n


# --------------------------------------------------------------------------
def csv_set(text: str) -> Set[str]:
    return {t.strip().upper() for t in str(text).split(",") if t.strip()}


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="swap-homolog",
        description="Replace a solute in an assembled system with a "
                    "homologue, keeping the reference box and surroundings.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--system", required=True,
                   help="assembled reference .gro/.pdb: solute plus whatever "
                        "surrounds it")
    p.add_argument("--target", required=True,
                   help="homologue .gro/.pdb: the solute alone")
    p.add_argument("--output", default="system_swapped.gro")
    p.add_argument("--aligned-target", metavar="FILE",
                   help="also write the superposed homologue alone, with the "
                        "box of --system (useful in VMD)")
    p.add_argument("--ref-top", nargs="*", default=[], metavar="ITP",
                   help="reference solute topology: defines the solute "
                        "exactly and gives its charge")
    p.add_argument("--target-top", nargs="*", default=[], metavar="ITP",
                   help="target solute topology: same, for the homologue")
    p.add_argument("--transfer", default="membrane,solvent,ions",
                   help="which parts of the reference to carry over: any of "
                        "membrane, solvent, ions; or 'all' or 'none'")
    p.add_argument("--cutoff", type=float, default=0.22,
                   help="clash distance in nm")
    p.add_argument("--tm-zmin", type=float, default=None,
                   help="lower z of the bilayer core (auto-detected if unset)")
    p.add_argument("--tm-zmax", type=float, default=None)
    p.add_argument("--tm-weight", type=float, default=10.0,
                   help="weight of transmembrane CA atoms in the fit; 1 "
                        "disables the weighting, for a soluble system")
    p.add_argument("--bilayer-atom", default="P",
                   help="atom name marking the lipid head group")
    p.add_argument("--water-resnames", default=DEFAULT_WATER)
    p.add_argument("--ion-resnames", default=DEFAULT_IONS)
    p.add_argument("--solute-resnames", default="",
                   help="extra residue names to count as solute")
    p.add_argument("--lipid-resnames", default="",
                   help="restrict the membrane to these names; by default "
                        "anything that is not solute, water or ion")
    p.add_argument("--anion", default="CL", help="ion added to lower charge")
    p.add_argument("--cation", default="NA", help="ion added to raise charge")
    p.add_argument("--no-rebalance", action="store_true",
                   help="do not add ions to restore the net charge")
    p.add_argument("--version", action="version",
                   version="swap-homolog %s" % __version__)
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)

    water = csv_set(args.water_resnames)
    ions = csv_set(args.ion_resnames)
    lipids = csv_set(args.lipid_resnames)

    want = csv_set(args.transfer)
    if "ALL" in want:
        want = {"MEMBRANE", "SOLVENT", "IONS"}
    elif "NONE" in want:
        want = set()
    unknown = want - {"MEMBRANE", "SOLVENT", "IONS"}
    if unknown:
        sys.exit("--transfer: unknown part(s) %s" % ", ".join(sorted(unknown)))

    print("Reading %s ..." % args.system, flush=True)
    sysf = load_structure(args.system)
    print("Reading %s ..." % args.target, flush=True)
    tgtf = load_structure(args.target)
    print("  system: %d atoms | target: %d atoms"
          % (len(sysf.xyz), len(tgtf.xyz)))
    if sysf.box is None or not np.any(sysf.box):
        print("  WARNING: --system carries no box; the output will have none "
              "and GROMACS will refuse it.")

    sys_blocks = residue_blocks(sysf.resnum, sysf.resname, sysf.chain)
    tgt_blocks = residue_blocks(tgtf.resnum, tgtf.resname, tgtf.chain)

    # ---- 1. what counts as solute --------------------------------------
    ref_mols = topology_atoms(args.ref_top) if args.ref_top else []
    tgt_mols = topology_atoms(args.target_top) if args.target_top else []

    if ref_mols:
        n_sol = solute_span_from_topology(sysf, ref_mols, "--ref-top")
        print("  solute from --ref-top: %d molecule(s), %d atoms, matched "
              "atom for atom" % (len(ref_mols), n_sol))
        sol_idx = [i for i, (s, _e) in enumerate(sys_blocks) if s < n_sol]
    else:
        names = {str(tgtf.resname[s]) for s, _ in tgt_blocks}
        names |= set(T.AA3TO1) | csv_set(args.solute_resnames)
        names -= water | ions
        sol_idx = [i for i, (s, _e) in enumerate(sys_blocks)
                   if str(sysf.resname[s]) in names]
        print("  solute from residue names (%d name(s) taken from --target)"
              % len(names))
    if tgt_mols:
        solute_span_from_topology(tgtf, tgt_mols, "--target-top")

    solute_block_set = set(sol_idx)
    mem_idx, slv_idx = [], []
    for i, (s, _e) in enumerate(sys_blocks):
        if i in solute_block_set:
            continue
        rn = str(sysf.resname[s])
        if rn in water:
            if "SOLVENT" in want:
                slv_idx.append(i)
        elif rn in ions:
            if "IONS" in want:
                slv_idx.append(i)
        elif not lipids or rn in lipids:
            if "MEMBRANE" in want:
                mem_idx.append(i)
        elif "SOLVENT" in want:
            slv_idx.append(i)

    if not sol_idx:
        sys.exit("No residue of --system was identified as solute.")

    def atoms_of(idxs):
        out: List[int] = []
        for bi in idxs:
            out.extend(range(*sys_blocks[bi]))
        return np.array(out, dtype=np.int64)

    a_sol, a_mem, a_slv = atoms_of(sol_idx), atoms_of(mem_idx), atoms_of(slv_idx)
    print("  old solute: %d atoms | transferring membrane %d, solvent+ions %d"
          % (len(a_sol), len(a_mem), len(a_slv)))

    # ---- 2. locate the bilayer ------------------------------------------
    if args.tm_zmin is not None and args.tm_zmax is not None:
        zmin, zmax = args.tm_zmin, args.tm_zmax
    elif len(a_mem) and args.tm_weight != 1.0:
        head = np.array([sysf.xyz[i][2] for i in a_mem
                         if sysf.aname[i] == args.bilayer_atom])
        if len(head) < 10:
            head = sysf.xyz[a_mem][:, 2]
        mid = head.mean()
        zmin, zmax = head[head < mid].mean(), head[head >= mid].mean()
        print("  bilayer core: z = %.2f to %.2f nm" % (zmin, zmax))
    else:
        zmin, zmax = float("inf"), float("-inf")   # no weighting
        print("  no membrane in play: unweighted fit")

    # ---- 3. superpose, chain by chain, by sequence alignment ------------
    oldp = [ch for ch in split_chains(sysf, sys_blocks, sol_idx,
                                      molecule_bounds(ref_mols) if ref_mols else None)
            if any(str(sysf.resname[sys_blocks[b][0]]) in T.AA3TO1 for b in ch)]
    tgtp = [ch for ch in split_chains(tgtf, tgt_blocks, range(len(tgt_blocks)),
                                      molecule_bounds(tgt_mols) if tgt_mols else None)
            if any(str(tgtf.resname[tgt_blocks[b][0]]) in T.AA3TO1 for b in ch)]
    print("  protein chains: %d in system, %d in target" % (len(oldp), len(tgtp)))
    if len(oldp) != len(tgtp):
        sys.exit("Chain count differs (%d vs %d); superpose manually."
                 % (len(oldp), len(tgtp)))

    ref_pts, mob_pts, wts = [], [], []
    for ci, (och, tch) in enumerate(zip(oldp, tgtp)):
        a_seq, a_blk = sequence_of(sysf, sys_blocks, och)
        b_seq, b_blk = sequence_of(tgtf, tgt_blocks, tch)
        pairs, _score = T.align_global(a_seq, b_seq)
        nmatch = nident = nca = 0
        for x, y in pairs:
            if x is None or y is None:
                continue
            nmatch += 1
            nident += (a_seq[x] == b_seq[y])
            ca_o = ca_of_block(sysf, sys_blocks, a_blk[x])
            ca_t = ca_of_block(tgtf, tgt_blocks, b_blk[y])
            if ca_o is None or ca_t is None:
                continue
            nca += 1
            ref_pts.append(ca_o)
            mob_pts.append(ca_t)
            wts.append(args.tm_weight if zmin <= ca_o[2] <= zmax else 1.0)
        print("    chain %d: %d vs %d residues, %d aligned (%.2f%% identity), "
              "%d CA pairs" % (ci + 1, len(a_seq), len(b_seq), nmatch,
                               100.0 * nident / nmatch if nmatch else 0.0, nca))
        if nmatch and nident / nmatch < 0.30:
            print("      WARNING: identity under 30%; check that the chains "
                  "correspond and that these really are homologues.")

    if len(ref_pts) < 3:
        sys.exit("Too few aligned CA atoms (%d) to superpose." % len(ref_pts))
    ref_pts, mob_pts = np.asarray(ref_pts), np.asarray(mob_pts)
    wts = np.asarray(wts)
    ntm = int((wts > 1).sum())
    print("  %d CA pairs (%d transmembrane, weighted %.0fx)"
          % (len(ref_pts), ntm, args.tm_weight))

    R, t, rmsd_w = weighted_kabsch(mob_pts, ref_pts,
                                   wts if ntm else None)
    moved = mob_pts @ R + t
    rmsd_all = float(np.sqrt(((moved - ref_pts) ** 2).sum(1).mean()))
    tm = wts > 1
    rmsd_tm = (float(np.sqrt(((moved[tm] - ref_pts[tm]) ** 2).sum(1).mean()))
               if tm.any() else float("nan"))
    print("  RMSD after fit: weighted %.3f | overall %.3f | TM %.3f nm"
          % (rmsd_w, rmsd_all, rmsd_tm))
    if rmsd_all > 0.5:
        print("    NOTE: an overall RMSD this large between homologues can "
              "mean a real conformational difference -- or a mis-pairing. "
              "Check the identity printed per chain above.")

    new_xyz = tgtf.xyz @ R + t

    # ---- 4. remove clashes ----------------------------------------------
    heavy = new_xyz[[not str(a).startswith("H") for a in tgtf.aname]]
    print("  searching for clashes against %d heavy atoms ..." % len(heavy),
          flush=True)
    tree = cKDTree(heavy)

    def prune(idxs, label):
        if not idxs:
            return idxs
        atoms = atoms_of(idxs)
        hit = np.zeros(len(sysf.xyz), bool)
        hit[atoms] = np.array([len(x) > 0 for x in
                               tree.query_ball_point(sysf.xyz[atoms],
                                                     args.cutoff)])
        kept, removed = [], Counter()
        for bi in idxs:
            s, e = sys_blocks[bi]
            if hit[s:e].any():
                removed[str(sysf.resname[s])] += 1
            else:
                kept.append(bi)
        n = sum(removed.values())
        print("    %s: %d residues removed %s"
              % (label, n, dict(removed) if n else ""))
        return kept

    mem_idx = prune(mem_idx, "membrane")
    slv_idx = prune(slv_idx, "solvent/ions")

    # ---- 5. restore the net charge --------------------------------------
    def topo_charge(mols):
        return (sum(a.charge for m in mols for a in m.atoms) if mols else None)

    def formal(idxs, frame=None, blocks=None):
        frame = frame or sysf
        blocks = blocks if blocks is not None else sys_blocks
        return sum(FORMAL_CHARGE.get(str(frame.resname[blocks[bi][0]]), 0)
                   for bi in idxs)

    q_new_sol = topo_charge(tgt_mols)
    if q_new_sol is None:
        q_new_sol = formal(range(len(tgt_blocks)), tgtf, tgt_blocks)
        src_new = "formal table"
    else:
        src_new = "topology"
    q_old_sol = topo_charge(ref_mols)
    src_old = "topology" if q_old_sol is not None else "formal table"
    if q_old_sol is None:
        q_old_sol = formal(sol_idx)

    q_env_all = formal([i for i in range(len(sys_blocks))
                        if i not in solute_block_set])
    q_env_keep = formal(mem_idx) + formal(slv_idx)
    q_old_total = q_old_sol + q_env_all
    q_new_total = q_new_sol + q_env_keep
    print("  charge: solute %+.3f -> %+.3f (%s / %s)"
          % (q_old_sol, q_new_sol, src_old, src_new))
    print("  system: %+.3f -> %+.3f" % (q_old_total, q_new_total))
    if abs(q_old_total) > 1e-4:
        print("  WARNING: the reference system does not come out neutral "
              "(%+.3f)." % q_old_total)
        if not ref_mols:
            print("           Pass --ref-top for exact charges; otherwise a "
                  "charged residue is missing from FORMAL_CHARGE.")
        print("           The fix below preserves that value rather than "
              "forcing zero. Check grompp's qtot.")

    new_ions: List[Tuple[str, np.ndarray]] = []
    delta = int(round(q_new_total - q_old_total))
    if delta and args.no_rebalance:
        print("  charge differs by %+d; --no-rebalance, so no ions added."
              % delta)
    elif delta:
        nm = args.anion.upper() if delta > 0 else args.cation.upper()
        pool = [bi for bi in slv_idx
                if str(sysf.resname[sys_blocks[bi][0]]) in water]
        need = abs(delta)
        if len(pool) < need:
            print("  warning: only %d waters available for %d charges"
                  % (len(pool), need))
            need = len(pool)
        if need:
            firsts = []
            for bi in pool:
                s, e = sys_blocks[bi]
                pick = s
                for i in range(s, e):
                    if not str(sysf.aname[i]).startswith("H"):
                        pick = i
                        break
                firsts.append(pick)
            cz = sysf.xyz[np.array(firsts)]
            d, _ = tree.query(cz)
            chosen, picked = [], []
            for oi in np.argsort(-d):          # furthest from the solute first
                if all(np.linalg.norm(cz[oi] - c) > 0.5 for c in picked):
                    chosen.append(pool[oi])
                    picked.append(cz[oi])
                if len(chosen) == need:
                    break
            drop = set(chosen)
            slv_idx = [bi for bi in slv_idx if bi not in drop]
            new_ions = [(nm, p) for p in picked]
            print("  added %d %s in place of %d waters"
                  % (len(new_ions), nm, len(new_ions)))

    # ---- 6. assemble and write ------------------------------------------
    out_atoms: List[_A] = []
    out_xyz: List[np.ndarray] = []
    rid, last = 0, None
    for i in range(len(tgtf.xyz)):
        key = (int(tgtf.resnum[i]), str(tgtf.resname[i]),
               None if tgtf.chain is None else tgtf.chain[i])
        if key != last:
            rid += 1
            last = key
        out_atoms.append(_A(rid, str(tgtf.resname[i]), str(tgtf.aname[i])))
        out_xyz.append(new_xyz[i])
    n_solute_out = len(out_atoms)

    for group in (mem_idx, slv_idx):
        for bi in group:
            s, e = sys_blocks[bi]
            rid += 1
            for i in range(s, e):
                out_atoms.append(_A(rid, str(sysf.resname[i]),
                                    str(sysf.aname[i])))
                out_xyz.append(sysf.xyz[i])
    for nm, xyz in new_ions:
        rid += 1
        out_atoms.append(_A(rid, nm, nm))
        out_xyz.append(xyz)

    out_xyz_arr = np.asarray(out_xyz)
    print("Writing %s (%d atoms) ..." % (args.output, len(out_atoms)),
          flush=True)
    G.write_gro(out_atoms, out_xyz_arr, args.output,
                "homolog swapped into reference system", sysf.box)
    if args.aligned_target:
        G.write_gro(out_atoms[:n_solute_out], out_xyz_arr[:n_solute_out],
                    args.aligned_target,
                    "aligned homolog (box inherited from system)", sysf.box)
        print("Also wrote %s (%d atoms, box inherited from --system)"
              % (args.aligned_target, n_solute_out))

    # ---- 7. report what topol.top needs ----------------------------------
    counts: Counter = Counter()
    seen = None
    for a in out_atoms[n_solute_out:]:
        if (a.resnr, a.resname) != seen:
            counts[a.resname] += 1
            seen = (a.resnr, a.resname)
    print("\n--- update the [ molecules ] section of topol.top ---")
    if tgt_mols:
        for m in tgt_mols:
            print("  %-8s 1" % m.name)
    else:
        print("  (the target's own moleculetype(s) first, in file order)")
    for rn in sorted(counts):
        print("  %-8s %d" % (rn, counts[rn]))
    print("\nNext: energy minimisation with position restraints on the "
          "solute, then\nNVT/NPT equilibration with the restraints released "
          "gradually.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
