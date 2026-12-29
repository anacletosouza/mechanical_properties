"""
gt_geometry.py -- coordinate reconstruction for glycotransfer.

Three jobs:

  1. Give every atom of the transferred topology a position.  Heavy atoms come
     from the target structure; hydrogens and any heavy atom the target lacks
     are rebuilt by *local-frame transfer* from the reference: the atom's
     position is expressed in an orthonormal frame built from three of its
     bonded neighbours in the reference and that frame is re-made in the
     target.  Because the frame comes from three real atoms, bond lengths,
     angles and chirality follow from the reference rather than from a guess.

  2. Decide whether an ASN / SER / THR acceptor side chain points into the
     protein, and if so rotate it outwards.  The search is in torsion space
     (chi1, chi2 only), so the backbone cannot move and no bond length or
     angle can be distorted: what comes out is a rotamer of the same residue.
     The objective combines a soft-core clash term, evaluated on the *real*
     glycan that is about to be attached, with an outward-orientation term.

  3. Attach the glycan.  The tree is placed by superposing the three reference
     atoms that define the attachment frame onto their target counterparts,
     which reproduces the glycosidic bond length, both bond angles and the
     amide improper exactly; the one remaining freedom, rotation about the
     N-glycosidic (or O-glycosidic) bond, is then relaxed against the same
     clash objective.

Units are nanometres throughout, to match GROMACS .gro files.  PDB input is
converted on read.
"""

from __future__ import annotations

import collections
import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.spatial import cKDTree

from gt_topology import AA3TO1, PDB_TO_CHARMM_ATOM, Molecule

# --------------------------------------------------------------------------
# element and radius tables
# --------------------------------------------------------------------------

#: van der Waals radii in nm, by element
VDW_NM = {"H": 0.120, "C": 0.170, "N": 0.155, "O": 0.152, "S": 0.180,
          "P": 0.180}
DEFAULT_VDW_NM = 0.170


def element_of(aname: str, mass: Optional[float] = None) -> str:
    """Element from a CHARMM atom name, with the mass as a tie-breaker."""
    if mass is not None:
        for el, m in (("H", 1.008), ("C", 12.011), ("N", 14.007),
                      ("O", 15.999), ("S", 32.06), ("P", 30.974)):
            if abs(mass - m) < 0.3:
                return el
    nm = aname.strip()
    if not nm:
        return "C"
    if nm[0].isdigit():
        nm = nm[1:]
    if nm[:1] == "H":
        return "H"
    return nm[:1].upper()


# --------------------------------------------------------------------------
# coordinate readers / writers
# --------------------------------------------------------------------------

@dataclass
class Frame:
    """A coordinate set: parallel arrays plus the box."""
    resnum: np.ndarray
    resname: np.ndarray
    aname: np.ndarray
    xyz: np.ndarray                  # (N, 3) in nm
    box: Optional[np.ndarray] = None
    chain: Optional[np.ndarray] = None


def read_gro(path: str) -> Frame:
    with open(path) as fh:
        fh.readline()
        n = int(fh.readline())
        rn = np.empty(n, np.int32)
        rnm = np.empty(n, object)
        an = np.empty(n, object)
        xyz = np.empty((n, 3), np.float64)
        for i in range(n):
            l = fh.readline()
            rn[i] = int(l[0:5])
            rnm[i] = l[5:10].strip()
            an[i] = l[10:15].strip()
            xyz[i] = (float(l[20:28]), float(l[28:36]), float(l[36:44]))
        tail = fh.readline().split()
        box = np.array([float(x) for x in tail]) if tail else None
    return Frame(rn, rnm, an, xyz, box)


def read_pdb(path: str, chains: Optional[Sequence[str]] = None
             ) -> Dict[str, List[Tuple[int, str, Dict[str, np.ndarray]]]]:
    """Read a PDB into {chain: [(resnum, resname, {atomname: xyz_nm})]}.

    Altlocs other than the first are dropped; insertion codes are refused,
    because residue numbering is what the transfer keys on.
    """
    out: Dict[str, List] = collections.defaultdict(list)
    index: Dict[Tuple[str, int], int] = {}
    icodes: Set[str] = set()
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        ch = line[21]
        if chains is not None and ch not in chains:
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        icode = line[26]
        if icode != " ":
            icodes.add(icode)
            continue
        resnum = int(line[22:26])
        resname = line[17:20].strip()
        aname = line[12:16].strip()
        xyz = np.array([float(line[30:38]), float(line[38:46]),
                        float(line[46:54])]) * 0.1
        key = (ch, resnum)
        if key not in index:
            index[key] = len(out[ch])
            out[ch].append((resnum, resname, {}))
        out[ch][index[key]][2].setdefault(aname, xyz)
    if icodes:
        raise ValueError(
            f"{path}: residues with insertion codes {sorted(icodes)} were "
            "skipped; renumber the structure before transferring")
    return dict(out)


def write_gro(mol_atoms: Sequence, xyz: np.ndarray, path: str,
              title: str, box: Optional[np.ndarray] = None) -> None:
    n = len(mol_atoms)
    with open(path, "w") as fh:
        fh.write(f"{title}\n{n:5d}\n")
        for i, a in enumerate(mol_atoms):
            fh.write(f"{a.resnr % 100000:5d}{a.resname[:5]:<5s}"
                     f"{a.aname[:5]:>5s}{(i + 1) % 100000:5d}"
                     f"{xyz[i, 0]:8.3f}{xyz[i, 1]:8.3f}{xyz[i, 2]:8.3f}\n")
        if box is None:
            box = np.array([0.0, 0.0, 0.0])
        fh.write("".join(f"{v:10.5f}" for v in box) + "\n")


def write_pdb(mol_atoms: Sequence, xyz: np.ndarray, path: str,
              chain_of_atom: Sequence[str], title: str = "") -> None:
    with open(path, "w") as fh:
        if title:
            fh.write(f"TITLE     {title}\n")
        serial = 0
        last_chain = None
        for i, a in enumerate(mol_atoms):
            ch = chain_of_atom[i]
            if last_chain is not None and ch != last_chain:
                serial += 1
                fh.write(f"TER   {serial:5d}\n")
            last_chain = ch
            serial += 1
            el = element_of(a.aname, a.mass)
            nm = a.aname if len(a.aname) >= 4 else f" {a.aname:<3s}"
            fh.write(f"ATOM  {serial % 100000:5d} {nm:<4s}{a.resname[:4]:>4s}"
                     f" {ch}{a.resnr % 10000:4d}    "
                     f"{xyz[i,0]*10:8.3f}{xyz[i,1]*10:8.3f}{xyz[i,2]*10:8.3f}"
                     f"{1.0:6.2f}{0.0:6.2f}          {el:>2s}\n")
        fh.write("END\n")


# --------------------------------------------------------------------------
# linear algebra
# --------------------------------------------------------------------------

def kabsch(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """Rigid transform taking P onto Q.  Returns (R, t, rmsd) with x -> xR + t."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = (Vt.T @ D @ U.T).T
    t = qc - pc @ R
    rmsd = float(np.sqrt(np.mean(np.sum((P @ R + t - Q) ** 2, axis=1))))
    return R, t, rmsd


def orthonormal_frame(a: np.ndarray, b: np.ndarray, c: np.ndarray
                      ) -> Optional[np.ndarray]:
    """Frame at `a` from neighbours `b` and `c`; None if nearly collinear."""
    e1 = b - a
    n1 = np.linalg.norm(e1)
    if n1 < 1e-9:
        return None
    e1 = e1 / n1
    v = c - a
    v = v - np.dot(v, e1) * e1
    n2 = np.linalg.norm(v)
    if n2 < 1e-4:
        return None
    e2 = v / n2
    return np.stack([e1, e2, np.cross(e1, e2)])


def rotate_about_axis(points: np.ndarray, p0: np.ndarray, axis: np.ndarray,
                      angle: float) -> np.ndarray:
    """Rodrigues rotation of `points` about the line (p0, axis)."""
    k = axis / np.linalg.norm(axis)
    v = points - p0
    c, s = math.cos(angle), math.sin(angle)
    return (v * c + np.cross(k, v) * s
            + np.outer(v @ k, k) * (1.0 - c)) + p0


def dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))


# --------------------------------------------------------------------------
# building missing atoms
# --------------------------------------------------------------------------

class GeometrySource:
    """Reference coordinates indexed by (molecule, residue index, atom name)."""

    def __init__(self, molecules: Sequence[Molecule], frame: Frame,
                 offsets: Dict[str, int]):
        self.mol = {m.name: m for m in molecules}
        self.frame = frame
        self.offsets = offsets
        self.adj = {m.name: m.adjacency() for m in molecules}

    def xyz(self, mol_name: str, nr: int) -> np.ndarray:
        return self.frame.xyz[self.offsets[mol_name] + nr - 1]

    def residue_atoms(self, mol_name: str, ri: int) -> Dict[str, int]:
        m = self.mol[mol_name]
        return {m.by_nr[nr].aname: nr for nr in m.res_atoms[ri]}

    def neighbourhood(self, mol_name: str, ri: int, radius: int = 2
                      ) -> Dict[str, int]:
        """Atoms of residue `ri` plus those within `radius` bonds of it."""
        m = self.mol[mol_name]
        adj = self.adj[mol_name]
        core = set(m.res_atoms[ri])
        shell = set(core)
        for _ in range(radius):
            shell |= {v for u in shell for v in adj.get(u, ())}
        out = {}
        for nr in shell:
            a = m.by_nr[nr]
            tag = a.aname if nr in core else f"{a.aname}@{m.res_of_atom[nr]}"
            out[tag] = nr
        return out


def build_missing_atoms(target_names: Sequence[str],
                        placed: Dict[str, np.ndarray],
                        donor_atoms: Dict[str, np.ndarray],
                        donor_adj: Dict[str, List[str]],
                        max_rounds: int = 6, max_anchor_depth: int = 4
                        ) -> Tuple[Dict[str, np.ndarray], List[str]]:
    """Place the atoms of `target_names` that `placed` lacks.

    `donor_atoms` are reference coordinates for the same atom names, and
    `donor_adj` the reference bond graph restricted to those names.  Each
    missing atom is positioned from three already-placed atoms, chosen by
    graph distance in the donor and then by distance in space.

    Anchors are kept within `max_anchor_depth` bonds of the atom being placed,
    so the frame is built from atoms whose geometry relative to it is rigid.
    A distant anchor would otherwise let a torsional difference between donor
    and target throw the atom metres off its bond.
    """
    coords = dict(placed)
    missing = [a for a in target_names if a not in coords and a in donor_atoms]
    failed: List[str] = []

    # graph distance from each missing atom to every donor atom
    def bfs(src: str) -> Dict[str, int]:
        dist = {src: 0}
        q = collections.deque([src])
        while q:
            u = q.popleft()
            for v in donor_adj.get(u, ()):
                if v not in dist:
                    dist[v] = dist[u] + 1
                    q.append(v)
        return dist

    for _ in range(max_rounds):
        progress = False
        still: List[str] = []
        for a in missing:
            dist = bfs(a)
            cands = [x for x in coords
                     if x in donor_atoms and x in dist and x != a
                     and dist[x] <= max_anchor_depth]
            cands.sort(key=lambda x: (dist[x],
                                      np.linalg.norm(donor_atoms[x]
                                                     - donor_atoms[a])))
            # bond lengths this atom must reproduce, from the donor
            want = [(nb, float(np.linalg.norm(donor_atoms[a]
                                              - donor_atoms[nb])))
                    for nb in donor_adj.get(a, ())
                    if nb in coords and nb in donor_atoms]

            placed_ok = False
            for i in range(len(cands)):
                for j in range(i + 1, min(i + 5, len(cands))):
                    for k in range(j + 1, min(j + 6, len(cands))):
                        A, B, C = cands[i], cands[j], cands[k]
                        Fd = orthonormal_frame(donor_atoms[A], donor_atoms[B],
                                               donor_atoms[C])
                        Ft = orthonormal_frame(coords[A], coords[B], coords[C])
                        if Fd is None or Ft is None:
                            continue
                        p = coords[A] + (Fd @ (donor_atoms[a]
                                               - donor_atoms[A])) @ Ft
                        # reject a frame that does not reproduce the bonds
                        if any(abs(np.linalg.norm(p - coords[nb]) - d0) > 0.02
                               for nb, d0 in want):
                            continue
                        coords[a] = p
                        placed_ok = True
                        break
                    if placed_ok:
                        break
                if placed_ok:
                    break
            if not placed_ok:
                still.append(a)
                continue
            progress = True
        missing = still
        if not progress:
            break
    failed = list(missing)
    return coords, failed


# --------------------------------------------------------------------------
# clash scoring
# --------------------------------------------------------------------------

class Environment:
    """Everything a moving group must avoid, as a KD-tree of spheres."""

    def __init__(self, xyz: np.ndarray, radii: np.ndarray):
        self.xyz = xyz
        self.radii = radii
        self.tree = cKDTree(xyz) if len(xyz) else None

    def clash(self, points: np.ndarray, radii: np.ndarray,
              tolerance: float = 0.80, k: int = 8) -> float:
        """Soft-core overlap: sum of squared interpenetration, in nm^2.

        `tolerance` scales the sum of radii, so ordinary contacts at ~0.8 of
        the vdW sum cost nothing and only real overlap is penalised.
        """
        if self.tree is None or not len(points):
            return 0.0
        kk = min(k, len(self.xyz))
        d, idx = self.tree.query(points, k=kk)
        if kk == 1:
            d = d[:, None]
            idx = idx[:, None]
        rsum = (radii[:, None] + self.radii[idx]) * tolerance
        over = np.clip(rsum - d, 0.0, None)
        return float(np.sum(over ** 2))


def pair_clash(A: np.ndarray, ra: np.ndarray, B: np.ndarray, rb: np.ndarray,
               tolerance: float = 0.80) -> float:
    """Soft-core overlap between two small explicit groups."""
    if not len(A) or not len(B):
        return 0.0
    d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=2)
    rsum = (ra[:, None] + rb[None, :]) * tolerance
    return float(np.sum(np.clip(rsum - d, 0.0, None) ** 2))


def count_clashes(points: np.ndarray, radii: np.ndarray, env: "Environment",
                  tolerance: float = 0.80, k: int = 24) -> Tuple[int, float]:
    """Number of overlapping heavy-atom pairs and the closest contact (nm)."""
    if env.tree is None or not len(points):
        return 0, float("inf")
    kk = min(k, len(env.xyz))
    d, idx = env.tree.query(points, k=kk)
    if kk == 1:
        d, idx = d[:, None], idx[:, None]
    rsum = (radii[:, None] + env.radii[idx]) * tolerance
    return int(np.sum(d < rsum)), float(d.min())


def outward_normal(point: np.ndarray, env_xyz: np.ndarray,
                   tree: cKDTree, radius: float = 1.5,
                   fallback_centre: Optional[np.ndarray] = None) -> np.ndarray:
    """Local outward direction: away from the surrounding protein mass."""
    idx = tree.query_ball_point(point, radius)
    if len(idx) >= 10:
        v = point - env_xyz[idx].mean(0)
        n = np.linalg.norm(v)
        if n > 1e-6:
            return v / n
    if fallback_centre is not None:
        v = point - fallback_centre
        n = np.linalg.norm(v)
        if n > 1e-6:
            return v / n
    return np.array([0.0, 0.0, 1.0])


# --------------------------------------------------------------------------
# side-chain torsions
# --------------------------------------------------------------------------

def bond_path(adj: Dict[str, List[str]], start: str, end: str
              ) -> Optional[List[str]]:
    prev = {start: None}
    q = collections.deque([start])
    while q:
        u = q.popleft()
        if u == end:
            path = []
            while u is not None:
                path.append(u)
                u = prev[u]
            return path[::-1]
        for v in adj.get(u, ()):
            if v not in prev:
                prev[v] = u
                q.append(v)
    return None


@dataclass
class SiteGeometry:
    """Everything needed to re-orient one acceptor side chain."""
    name: str                       # e.g. "ASN331"
    attach: str                     # ND2 / OG / OG1
    path: List[str]                 # CA .. attach
    torsions: List[Tuple[str, str]]  # rotatable bonds moving the attach atom
    moving: Dict[Tuple[str, str], List[str]]   # per bond: atoms that move


def side_chain_torsions(res_atoms: Sequence[str],
                        adj: Dict[str, List[str]],
                        attach: str, name: str) -> Optional[SiteGeometry]:
    """Rotatable bonds between CA and the glycosylation acceptor atom.

    The last bond of the path -- the one the sugar is attached to -- is left
    out: it is the glycosidic torsion and is relaxed separately, after the
    graft.
    """
    path = bond_path(adj, "CA", attach)
    if path is None or len(path) < 3:
        return None
    bonds = [(path[i], path[i + 1]) for i in range(len(path) - 2)]
    moving: Dict[Tuple[str, str], List[str]] = {}
    inres = set(res_atoms)
    for (u, v) in bonds:
        # atoms reachable from v without going back through u
        seen, stack = {u, v}, [v]
        grp = []
        while stack:
            x = stack.pop()
            for y in adj.get(x, ()):
                if y in seen or y not in inres:
                    continue
                seen.add(y)
                grp.append(y)
                stack.append(y)
        moving[(u, v)] = grp
    return SiteGeometry(name=name, attach=attach, path=path,
                        torsions=bonds, moving=moving)


def exclusion_set(adj: Dict[int, Set[int]], moving: Set[int],
                  depth: int = 3) -> Set[int]:
    """Atoms within `depth` bonds of the moving group, excluding it.

    These are the 1-2, 1-3 and 1-4 partners of the group being packed.  They
    must be kept out of the clash term: the acceptor side chain and the first
    sugar are *bonded* to their neighbours, so counting those contacts as
    overlap puts a large constant floor under every site's score and makes
    every site look clashed.
    """
    shell = set(moving)
    frontier = set(moving)
    for _ in range(depth):
        nxt = {v for u in frontier for v in adj.get(u, ())} - shell
        shell |= nxt
        frontier = nxt
    return shell - moving


def anneal(energy, state0: np.ndarray, n_steps: int, rng: np.random.Generator,
           sigma_hi: float, sigma_lo: float, t_hi: float, t_lo: float,
           stop_at: float = 0.0, clash_of=None
           ) -> Tuple[np.ndarray, float, int, int]:
    """Metropolis Monte Carlo with a geometric annealing schedule.

    `energy(state)` returns the objective; `clash_of(state)` the part of it
    that must reach `stop_at` for the search to finish early.  Returns the
    best state, its energy, the number of accepted moves and the step at which
    it stopped.
    """
    cur = np.array(state0, dtype=float)
    e_cur = energy(cur)
    best, e_best = cur.copy(), e_cur
    n_acc = 0
    ndof = len(cur)
    for step in range(n_steps):
        f = step / max(1, n_steps - 1)
        sigma = sigma_hi * (sigma_lo / sigma_hi) ** f
        temp = t_hi * (t_lo / t_hi) ** f
        trial = cur.copy()
        k = int(rng.integers(ndof))
        trial[k] += rng.normal(0.0, sigma)
        e_try = energy(trial)
        d = e_try - e_cur
        if d <= 0.0 or rng.random() < math.exp(-d / max(temp, 1e-12)):
            cur, e_cur = trial, e_try
            n_acc += 1
            if e_cur < e_best:
                best, e_best = cur.copy(), e_cur
                if clash_of is not None and clash_of(best) <= stop_at:
                    return best, e_best, n_acc, step + 1
    return best, e_best, n_acc, n_steps


def apply_torsions(coords: Dict[str, np.ndarray], sg: SiteGeometry,
                   angles: Sequence[float]) -> Dict[str, np.ndarray]:
    """Return a copy of `coords` with the side-chain torsions incremented."""
    out = {k: v.copy() for k, v in coords.items()}
    for (u, v), ang in zip(sg.torsions, angles):
        if abs(ang) < 1e-12:
            continue
        grp = [a for a in sg.moving[(u, v)] if a in out]
        if not grp:
            continue
        P = np.array([out[a] for a in grp])
        P = rotate_about_axis(P, out[u], out[v] - out[u], ang)
        for a, p in zip(grp, P):
            out[a] = p
    return out
