"""
gt_topology.py -- GROMACS topology parsing and homology transfer of a
CHARMM-GUI parameterisation from a reference glycoprotein to a homologue.

Part of glycotransfer.  No dependencies beyond NumPy.

The transfer relies on two properties of a CHARMM-GUI / FF-converter topology:

  1. Bonded terms carry *no explicit parameters*: every line in [ bonds ],
     [ pairs ], [ angles ], [ dihedrals ], [ cmap ] holds atom indices and a
     function type only, so GROMACS resolves the parameters from the force
     field by atom type at grompp time.  A term may therefore be placed on a
     residue of a different type, provided the atom types of the target come
     from a template of the correct residue type.

  2. [ angles ], [ pairs ] and the proper dihedrals are fully determined by
     the bond graph.  This was verified against the reference used to develop
     this code: regenerating them from [ bonds ] reproduced all 45406 angles,
     66239 pairs and 67725 proper dihedrals of one protomer with no term
     missing and none added.

So the transfer only has to move the chemistry that is *not* implied by the
bond graph -- atom types and charges, bonds, improper dihedrals, CMAP terms
and restraints -- and then rebuild the rest from the graph.  Terms that cannot
be derived are moved as *residue-context patterns*: the residue offsets a term
spans, the atom name in each slot, and the residue names of that window.
"""

from __future__ import annotations

import collections
import itertools
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

# --------------------------------------------------------------------------
# residue vocabularies
# --------------------------------------------------------------------------

#: CHARMM protein residue names -> one-letter code (includes HIS tautomers)
AA3TO1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "HSD": "H",
    "HSE": "H", "HSP": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
    "TRP": "W", "TYR": "Y", "VAL": "V",
}

#: PDB -> CHARMM heavy-atom name aliases, per residue; "*" applies to all.
#: Anything neither listed nor matching by name is rebuilt from the template
#: geometry and reported.
PDB_TO_CHARMM_ATOM: Dict[str, Dict[str, str]] = {
    "ILE": {"CD1": "CD"},
    "*": {"OXT": "OT2"},   # PDB writes O/OXT, CHARMM CTER writes OT1/OT2
}

#: PDB residue name -> candidate CHARMM names, most common first
PDB_TO_CHARMM_RESNAME: Dict[str, Tuple[str, ...]] = {
    "HIS": ("HSD", "HSE", "HSP"),
    "HID": ("HSD",), "HIE": ("HSE",), "HIP": ("HSP",),
    "CYX": ("CYS",), "MSE": ("MET",),
}

#: number of leading integer columns that are atom indices, per section
SECTION_NATOMS: Dict[str, Optional[int]] = {
    "bonds": 2, "pairs": 2, "pairs_nb": 2, "angles": 3,
    "dihedrals": 4, "cmap": 5, "constraints": 2, "settles": 1,
    "exclusions": None,
    "position_restraints": 1, "distance_restraints": 2,
    "dihedral_restraints": 4, "angle_restraints": 4,
    "orientation_restraints": 2,
    "virtual_sites1": 2, "virtual_sites2": 3, "virtual_sites3": 4,
    "virtual_sites4": 5, "virtual_sitesn": None,
}

#: CHARMM carbohydrate residue names -> monosaccharide class.  Extend this
#: if the reference uses residues not listed here; an unknown name is
#: reported rather than silently ignored.
SUGAR_CLASS: Dict[str, str] = {
    "BGLCNA": "GlcNAc", "AGLCNA": "GlcNAc",
    "AGALNA": "GalNAc", "BGALNA": "GalNAc",
    "AMAN": "Man", "BMAN": "Man",
    "BGAL": "Gal", "AGAL": "Gal",
    "ANE5AC": "Neu5Ac", "BNE5AC": "Neu5Ac",
    "AFUC": "Fuc", "BFUC": "Fuc",
    "AXYL": "Xyl", "BXYL": "Xyl",
    "BGLC": "Glc", "AGLC": "Glc",
}

#: order in which sections are written after [ atoms ]
SECTION_ORDER = [
    "bonds", "pairs", "angles", "dihedrals", "cmap", "exclusions",
    "constraints", "settles", "virtual_sites2", "virtual_sites3",
    "position_restraints", "dihedral_restraints", "distance_restraints",
    "angle_restraints",
]

#: sections rebuilt from the bond graph instead of being transferred
DERIVED_SECTIONS = ("angles", "pairs")


# --------------------------------------------------------------------------
# data model
# --------------------------------------------------------------------------

@dataclass
class Atom:
    nr: int
    typ: str
    resnr: int
    resname: str
    aname: str
    cgnr: int
    charge: float
    mass: Optional[float] = None


@dataclass
class Section:
    """One [ name ] block.  `terms` are (atom-index tuple, trailing fields)."""
    name: str
    guard: Optional[str] = None
    header: List[str] = field(default_factory=list)
    terms: List[Tuple[Tuple[int, ...], List[str]]] = field(default_factory=list)


@dataclass
class Molecule:
    name: str
    nrexcl: int
    atoms: List[Atom] = field(default_factory=list)
    sections: List[Section] = field(default_factory=list)

    def index(self) -> None:
        self.by_nr = {a.nr: a for a in self.atoms}
        self.residues: List[Tuple[int, str]] = []
        self.res_atoms: List[List[int]] = []
        self.res_of_atom: Dict[int, int] = {}
        last = None
        for a in self.atoms:
            key = (a.resnr, a.resname)
            if key != last:
                self.residues.append(key)
                self.res_atoms.append([])
                last = key
            self.res_atoms[-1].append(a.nr)
            self.res_of_atom[a.nr] = len(self.residues) - 1

    def is_protein_res(self, ri: int) -> bool:
        return self.residues[ri][1] in AA3TO1

    def protein_res_indices(self) -> List[int]:
        return [i for i in range(len(self.residues)) if self.is_protein_res(i)]

    def glycan_res_indices(self) -> List[int]:
        return [i for i in range(len(self.residues)) if not self.is_protein_res(i)]

    def sequence(self) -> str:
        return "".join(AA3TO1[self.residues[i][1]]
                       for i in self.protein_res_indices())

    def bonds_of(self) -> List[Tuple[int, int]]:
        out = []
        for s in self.sections:
            if s.name == "bonds":
                out.extend((t[0][0], t[0][1]) for t in s.terms)
        return out

    def adjacency(self) -> Dict[int, Set[int]]:
        adj: Dict[int, Set[int]] = collections.defaultdict(set)
        for i, j in self.bonds_of():
            adj[i].add(j)
            adj[j].add(i)
        return adj

    def dihedral_blocks(self) -> Tuple[List, List]:
        """Split [ dihedrals ] into (propers funct 9, impropers funct 2)."""
        pro, imp = [], []
        for s in self.sections:
            if s.name != "dihedrals":
                continue
            for idx, tail in s.terms:
                (imp if tail and tail[0] == "2" else pro).append((idx, tail))
        return pro, imp


# --------------------------------------------------------------------------
# graph helpers
# --------------------------------------------------------------------------

def derive_angles(adj: Dict[int, Set[int]]) -> List[Tuple[int, int, int]]:
    out = []
    for j in sorted(adj):
        for i, k in itertools.combinations(sorted(adj[j]), 2):
            out.append((i, j, k))
    return out


def derive_propers(bonds: Sequence[Tuple[int, int]],
                   adj: Dict[int, Set[int]]) -> List[Tuple[int, int, int, int]]:
    seen, out = set(), []
    for j, k in bonds:
        for i in sorted(adj[j]):
            if i == k:
                continue
            for l in sorted(adj[k]):
                if l == j or l == i:
                    continue
                key = min((i, j, k, l), (l, k, j, i))
                if key in seen:
                    continue
                seen.add(key)
                out.append(key)
    return out


def derive_pairs(propers: Sequence[Tuple[int, int, int, int]],
                 bonds: Sequence[Tuple[int, int]],
                 angles: Sequence[Tuple[int, int, int]]) -> List[Tuple[int, int]]:
    b12 = {tuple(sorted(b)) for b in bonds}
    b13 = {tuple(sorted((a[0], a[2]))) for a in angles}
    seen, out = set(), []
    for i, j, k, l in propers:
        p = tuple(sorted((i, l)))
        if p in b12 or p in b13 or p in seen:
            continue
        seen.add(p)
        out.append(p)
    return out


# --------------------------------------------------------------------------
# parsing / writing
# --------------------------------------------------------------------------

_SEC_RE = re.compile(r"^\[\s*([A-Za-z_0-9]+)\s*\]")


def parse_itp(path: str) -> List[Molecule]:
    """Parse an .itp holding one or more [ moleculetype ] blocks."""
    mols: List[Molecule] = []
    cur: Optional[Molecule] = None
    sec: Optional[str] = None
    guards: List[str] = []
    pending: List[str] = []

    with open(path) as fh:
        for raw in fh:
            stripped = raw.strip()
            if stripped.startswith("#"):
                tok = stripped.split()
                if tok[0] in ("#ifdef", "#ifndef"):
                    guards.append(" ".join(tok))
                elif tok[0] == "#endif" and guards:
                    guards.pop()
                continue
            if not stripped:
                continue
            if stripped.startswith(";"):
                pending.append(stripped)
                continue
            body = stripped.split(";")[0].strip()
            if not body:
                continue

            m = _SEC_RE.match(body)
            if m:
                sec = m.group(1)
                if sec == "moleculetype":
                    cur = None
                elif cur is not None and sec != "atoms":
                    cur.sections.append(Section(
                        sec, guard=guards[-1] if guards else None,
                        header=pending[-3:]))
                pending = []
                continue

            fields = body.split()
            if sec == "moleculetype":
                cur = Molecule(name=fields[0], nrexcl=int(fields[1]))
                mols.append(cur)
                continue
            if cur is None:
                continue

            if sec == "atoms":
                cur.atoms.append(Atom(
                    nr=int(fields[0]), typ=fields[1], resnr=int(fields[2]),
                    resname=fields[3], aname=fields[4], cgnr=int(fields[5]),
                    charge=float(fields[6]),
                    mass=float(fields[7]) if len(fields) > 7 else None))
                continue

            if not cur.sections or cur.sections[-1].name != sec:
                cur.sections.append(Section(
                    sec, guard=guards[-1] if guards else None))
            n = SECTION_NATOMS.get(sec, 2)
            if n is None:
                idx, tail = tuple(int(f) for f in fields), []
            else:
                idx, tail = tuple(int(f) for f in fields[:n]), fields[n:]
            cur.sections[-1].terms.append((idx, tail))

    for mol in mols:
        mol.index()
    return mols


def write_itp(mol: Molecule, path: str, banner: Sequence[str] = ()) -> None:
    with open(path, "w") as fh:
        for b in banner:
            fh.write(f"; {b}\n")
        fh.write("\n[ moleculetype ]\n; name\tnrexcl\n")
        fh.write(f"{mol.name}\t{mol.nrexcl}\n\n")
        fh.write("[ atoms ]\n"
                 "; nr\ttype\tresnr\tresidu\tatom\tcgnr\tcharge\tmass\n")
        qtot = 0.0
        for a in mol.atoms:
            qtot += a.charge
            mass = "" if a.mass is None else f"{a.mass:11.4f}"
            fh.write(f"{a.nr:6d} {a.typ:>10s} {a.resnr:6d} {a.resname:>8s} "
                     f"{a.aname:>6s} {a.cgnr:6d} {a.charge:12.6f}{mass}"
                     f"   ; qtot {qtot:.3f}\n")
        fh.write("\n")

        order = {n: i for i, n in enumerate(SECTION_ORDER)}
        secs = sorted([s for s in mol.sections if s.terms],
                      key=lambda s: (order.get(s.name, 99), s.guard or "",
                                     s.terms[0][1][0] if s.terms[0][1] else ""))
        cur_guard = None
        for s in secs:
            if s.guard != cur_guard:
                if cur_guard is not None:
                    fh.write("#endif\n\n")
                if s.guard is not None:
                    fh.write(f"{s.guard}\n")
                cur_guard = s.guard
            fh.write(f"[ {s.name} ]\n")
            for h in s.header:
                fh.write(f"{h}\n")
            for idx, tail in s.terms:
                fh.write("".join(f"{i:6d} " for i in idx))
                if tail:
                    fh.write("  " + " ".join(f"{t:>8s}" for t in tail))
                fh.write("\n")
            fh.write("\n")
        if cur_guard is not None:
            fh.write("#endif\n")


# --------------------------------------------------------------------------
# sequence alignment (global, affine gaps)
# --------------------------------------------------------------------------

def align_global(a: str, b: str, match: float = 2.0, mismatch: float = -1.0,
                 gap_open: float = -11.0, gap_extend: float = -1.0
                 ) -> Tuple[List[Tuple[Optional[int], Optional[int]]], float]:
    """Needleman-Wunsch with affine gaps.

    Rows are vectorised; the within-row Iy recurrence is resolved with a
    running maximum, which keeps a 1300x1300 alignment well under a second.
    """
    n, m = len(a), len(b)
    NEG = -1e18
    A = np.frombuffer(a.encode(), dtype=np.uint8)
    B = np.frombuffer(b.encode(), dtype=np.uint8)

    M = np.full((n + 1, m + 1), NEG)
    Ix = np.full((n + 1, m + 1), NEG)
    Iy = np.full((n + 1, m + 1), NEG)
    M[0, 0] = 0.0
    if n:
        Ix[1:, 0] = gap_open + np.arange(n) * gap_extend
    if m:
        Iy[0, 1:] = gap_open + np.arange(m) * gap_extend

    jj = np.arange(m + 1, dtype=np.float64)
    for i in range(1, n + 1):
        sc = np.where(A[i - 1] == B, match, mismatch)
        prev = np.maximum(np.maximum(M[i - 1, :-1], Ix[i - 1, :-1]),
                          Iy[i - 1, :-1])
        M[i, 1:] = prev + sc
        Ix[i, :] = np.maximum(
            np.maximum(M[i - 1, :] + gap_open, Ix[i - 1, :] + gap_extend),
            Iy[i - 1, :] + gap_open)
        C = np.maximum(M[i, :], Ix[i, :]) + gap_open - jj * gap_extend
        run = np.maximum.accumulate(C)
        Iy[i, 1:] = run[:-1] + jj[1:] * gap_extend
        Iy[i, 0] = NEG

    i, j = n, m
    state = int(np.argmax((M[n, m], Ix[n, m], Iy[n, m])))
    pairs: List[Tuple[Optional[int], Optional[int]]] = []
    while i > 0 or j > 0:
        if state == 0:
            pairs.append((i - 1, j - 1))
            state = int(np.argmax((M[i - 1, j - 1], Ix[i - 1, j - 1],
                                   Iy[i - 1, j - 1])))
            i -= 1
            j -= 1
        elif state == 1:
            pairs.append((i - 1, None))
            state = int(np.argmax((M[i - 1, j] + gap_open,
                                   Ix[i - 1, j] + gap_extend,
                                   Iy[i - 1, j] + gap_open)))
            i -= 1
        else:
            pairs.append((None, j - 1))
            state = int(np.argmax((M[i, j - 1] + gap_open,
                                   Ix[i, j - 1] + gap_open,
                                   Iy[i, j - 1] + gap_extend)))
            j -= 1
        if i == 0 and j > 0:
            state = 2
        elif j == 0 and i > 0:
            state = 1
    pairs.reverse()
    return pairs, float(max(M[n, m], Ix[n, m], Iy[n, m]))


# --------------------------------------------------------------------------
# reference analysis
# --------------------------------------------------------------------------

@dataclass
class GlycanTree:
    res_indices: List[int]
    root_atom: int            # the anomeric carbon bonded to the protein
    site_res: int             # protein residue index it hangs from
    site_atom_name: str       # ND2 / OG / OG1
    composition: List[str] = field(default_factory=list)
    code: str = ""            # FA2, M5, FA2G2S1, Hybrid G1, O-glycan, ...
    detail: Dict[str, object] = field(default_factory=dict)

    def summary(self) -> str:
        c = collections.Counter(SUGAR_CLASS.get(r, r) for r in self.composition)
        return f"{self.code} [" + " ".join(f"{k}{v}" for k, v in
                                           sorted(c.items())) + "]"


def glycan_code(mol: "Molecule", tree: GlycanTree,
                adj: Optional[Dict[int, Set[int]]] = None
                ) -> Tuple[str, Dict[str, object]]:
    """Name a glycan in the Oxford shorthand, from its linkage graph.

    The tree is rooted at the sugar bonded to the protein and walked
    outwards.  The classification follows the usual conventions:

      * no antenna at all (only mannose beyond the core) -> M<n>, n mannoses
      * one arm all-mannose and another carrying an antenna -> Hybrid
      * otherwise complex: F if the reducing GlcNAc carries a fucose,
        A<n> for n antennary GlcNAc, B for a bisecting GlcNAc,
        G<n> for n galactoses, S<n> for n sialic acids
      * a GalNAc at the reducing end is an O-glycan

    Counting antennae off the graph rather than from the composition is what
    makes this right for structures where a mannose sits inside an antenna:
    such a glycan has more than three mannoses yet is complex, not hybrid.
    """
    if adj is None:
        adj = mol.adjacency()
    tres = tree.res_indices
    inset = set(tres)
    radj: Dict[int, Set[int]] = collections.defaultdict(set)
    for ri in tres:
        for nr in mol.res_atoms[ri]:
            for v in adj.get(nr, ()):
                rj = mol.res_of_atom[v]
                if rj in inset and rj != ri:
                    radj[ri].add(rj)
                    radj[rj].add(ri)

    root = mol.res_of_atom[tree.root_atom]
    parent: Dict[int, Optional[int]] = {root: None}
    q = collections.deque([root])
    while q:
        u = q.popleft()
        for v in sorted(radj[u]):
            if v not in parent:
                parent[v] = u
                q.append(v)
    cls = {ri: SUGAR_CLASS.get(mol.residues[ri][1], "?") for ri in tres}
    unknown = sorted({mol.residues[ri][1] for ri in tres if cls[ri] == "?"})
    children: Dict[int, List[int]] = collections.defaultdict(list)
    for v, p in parent.items():
        if p is not None:
            children[p].append(v)

    n_gal = sum(1 for ri in tres if cls[ri] == "Gal")
    n_sia = sum(1 for ri in tres if cls[ri] == "Neu5Ac")
    n_man = sum(1 for ri in tres if cls[ri] == "Man")
    detail: Dict[str, object] = {"man": n_man, "gal": n_gal, "sia": n_sia,
                                 "residues": len(tres), "unknown": unknown}

    if cls[root] == "GalNAc":
        detail["kind"] = "O-linked"
        return "O-glycan", detail

    core_fuc = sum(1 for v in children[root] if cls[v] == "Fuc")
    second = [v for v in children[root] if cls[v] == "GlcNAc"]
    beta = next((v for v in children[second[0]] if cls[v] == "Man"), None) \
        if second else None

    bisect, arms = 0, []
    if beta is not None:
        for v in children[beta]:
            if cls[v] == "GlcNAc":
                bisect += 1
                continue
            sub, st = [], [v]
            while st:
                u = st.pop()
                sub.append(u)
                st.extend(children[u])
            arms.append(sub)

    antennae = sum(1 for ri in tres
                   if cls[ri] == "GlcNAc" and parent[ri] is not None
                   and cls[parent[ri]] == "Man") - bisect
    man_arms = [a for a in arms if all(cls[x] == "Man" for x in a)]
    ant_arms = [a for a in arms if any(cls[x] == "GlcNAc" for x in a)]
    detail.update(antennae=antennae, core_fucose=core_fuc, bisecting=bisect,
                  arms=[len(a) for a in arms], mannose_arms=len(man_arms),
                  kind="N-linked")

    if antennae == 0:
        return f"M{n_man}", detail
    if man_arms and ant_arms and max(len(a) for a in man_arms) >= 2:
        code = "Hybrid"
        if n_gal:
            code += f" G{n_gal}"
        if n_sia:
            code += f"S{n_sia}"
        return code, detail
    code = ("F" if core_fuc else "") + f"A{antennae}"
    if bisect:
        code += "B"
    if n_gal:
        code += f"G{n_gal}"
    if n_sia:
        code += f"S{n_sia}"
    return code, detail


@dataclass
class ResiduePatch:
    removed: List[str] = field(default_factory=list)
    added: List[Tuple[str, str, float, Optional[float], Optional[str]]] = \
        field(default_factory=list)
    changed: Dict[str, Tuple[str, float]] = field(default_factory=dict)

    def describe(self) -> str:
        bits = []
        if self.removed:
            bits.append("del " + ",".join(self.removed))
        if self.added:
            bits.append("add " + ",".join(a[0] for a in self.added))
        if self.changed:
            bits.append("mod " + ",".join(sorted(self.changed)))
        return "; ".join(bits) if bits else "identical"


@dataclass
class Pattern:
    section: str
    guard: Optional[str]
    offsets: Tuple[int, ...]
    names: Tuple[str, ...]
    resnames: Tuple[Tuple[int, str], ...]
    tail: Tuple[str, ...]


class Reference:
    """A parsed, analysed reference parameterisation."""

    #: sections moved as patterns; everything else is derived or grafted
    TRANSFERRED = ("bonds", "dihedrals", "cmap")

    def __init__(self, molecules: Sequence[Molecule]):
        self.molecules = list(molecules)
        self.by_name = {m.name: m for m in self.molecules}
        self.trees: Dict[str, List[GlycanTree]] = {}
        self.patches: Dict[Tuple[str, str], ResiduePatch] = {}
        self.plain_templates: Dict[str, Tuple[str, int]] = {}
        self.notes: List[str] = []
        self._analyse()

    # -- helpers --------------------------------------------------------
    def _signature(self, mol: Molecule, ri: int) -> Tuple:
        return tuple((mol.by_nr[nr].aname, mol.by_nr[nr].typ,
                      round(mol.by_nr[nr].charge, 6),
                      None if mol.by_nr[nr].mass is None
                      else round(mol.by_nr[nr].mass, 4))
                     for nr in mol.res_atoms[ri])

    # -- analysis -------------------------------------------------------
    def _analyse(self) -> None:
        for mol in self.molecules:
            gres = set(mol.glycan_res_indices())
            gatoms = {nr for ri in gres for nr in mol.res_atoms[ri]}
            adj = mol.adjacency()

            seen, comps = set(), []
            for nr in sorted(gatoms):
                if nr in seen:
                    continue
                stack, comp = [nr], []
                seen.add(nr)
                while stack:
                    u = stack.pop()
                    comp.append(u)
                    for v in adj.get(u, ()):
                        if v in gatoms and v not in seen:
                            seen.add(v)
                            stack.append(v)
                comps.append(comp)

            trees = []
            for comp in comps:
                root = site_ri = site_name = None
                for u in sorted(comp):
                    for v in adj.get(u, ()):
                        if v not in gatoms:
                            root, site_ri = u, mol.res_of_atom[v]
                            site_name = mol.by_nr[v].aname
                ris = sorted({mol.res_of_atom[u] for u in comp})
                if root is None:
                    raise ValueError(
                        f"{mol.name}: the glycan on residues {ris} is not "
                        "bonded to the protein; free sugars are not supported")
                trees.append(GlycanTree(
                    res_indices=ris, root_atom=root, site_res=site_ri,
                    site_atom_name=site_name,
                    composition=[mol.residues[r][1] for r in ris]))
            trees.sort(key=lambda t: t.root_atom)
            for t in trees:
                t.code, t.detail = glycan_code(mol, t, adj)
                if t.detail.get("unknown"):
                    self.notes.append(
                        f"{mol.name}: glycan at residue "
                        f"{mol.residues[t.site_res][0]} holds residue name(s) "
                        f"{t.detail['unknown']} that are not in SUGAR_CLASS, "
                        "so its code may be wrong")
            self.trees[mol.name] = trees

        # plain (unmodified, internal) template per residue name
        sig_count: Dict[str, collections.Counter] = \
            collections.defaultdict(collections.Counter)
        sig_where: Dict[Tuple[str, Tuple], Tuple[str, int]] = {}
        for mol in self.molecules:
            pres = mol.protein_res_indices()
            glyco = {t.site_res for t in self.trees[mol.name]}
            for pos, ri in enumerate(pres):
                if pos in (0, len(pres) - 1) or ri in glyco:
                    continue
                rn = mol.residues[ri][1]
                sig = self._signature(mol, ri)
                sig_count[rn][sig] += 1
                sig_where.setdefault((rn, sig), (mol.name, ri))
        for rn, ctr in sig_count.items():
            sig, _ = ctr.most_common(1)[0]
            self.plain_templates[rn] = sig_where[(rn, sig)]
        self.template_variants = {rn: len(c) for rn, c in sig_count.items()}
        for rn, k in self.template_variants.items():
            if k > 1:
                self.notes.append(
                    f"residue {rn} occurs in {k} parameter variants in the "
                    "reference (e.g. disulfide vs free CYS); the aligned "
                    "residue's own variant is used where available, otherwise "
                    "the most common one")

        # patches: glycosylation sites and chain termini
        for mol in self.molecules:
            pres = mol.protein_res_indices()
            for t in self.trees[mol.name]:
                rn = mol.residues[t.site_res][1]
                self.patches[("glyc", f"{rn}:{t.site_atom_name}")] = \
                    self._diff(mol, t.site_res, rn)
            for tag, ri in (("nter", pres[0]), ("cter", pres[-1])):
                rn = mol.residues[ri][1]
                self.patches[(tag, rn)] = self._diff(mol, ri, rn)
                self.patches.setdefault((tag, "*"), self.patches[(tag, rn)])

    def _diff(self, mol: Molecule, ri: int, rn: str) -> ResiduePatch:
        if rn not in self.plain_templates:
            raise ValueError(f"no plain template for residue {rn}")
        tmol_name, tri = self.plain_templates[rn]
        tmol = self.by_name[tmol_name]
        tmpl = {a: (ty, q, ms) for a, ty, q, ms in self._signature(tmol, tri)}
        here = {a: (ty, q, ms) for a, ty, q, ms in self._signature(mol, ri)}
        names = [mol.by_nr[n].aname for n in mol.res_atoms[ri]]
        p = ResiduePatch()
        for a in tmpl:
            if a not in here:
                p.removed.append(a)
        for a, (ty, q, ms) in here.items():
            if a not in tmpl:
                k = names.index(a)
                p.added.append((a, ty, q, ms, names[k - 1] if k else None))
            elif tmpl[a][:2] != (ty, q):
                p.changed[a] = (ty, q)
        return p

    # -- function types and restraint table ------------------------------
    def functs(self) -> Dict[str, List[str]]:
        acc: Dict[str, collections.Counter] = \
            collections.defaultdict(collections.Counter)
        for mol in self.molecules:
            for s in mol.sections:
                for _, tail in s.terms:
                    acc[s.name][tuple(tail)] += 1
        out = {sec: list(ctr.most_common(1)[0][0])
               for sec, ctr in acc.items() if sec != "dihedrals"}
        out["dihedrals_proper"] = ["9"]
        out["dihedrals_improper"] = ["2"]
        for tail, _ in acc["dihedrals"].most_common():
            if tail and tail[0] == "9":
                out["dihedrals_proper"] = list(tail)
            elif tail and tail[0] == "2":
                out["dihedrals_improper"] = list(tail)
        return out

    def position_restraint_table(self
                                 ) -> Tuple[Dict[Tuple[str, str], List[str]], List[str]]:
        acc: Dict[Tuple[str, str], collections.Counter] = \
            collections.defaultdict(collections.Counter)
        for mol in self.molecules:
            for s in mol.sections:
                if s.name != "position_restraints":
                    continue
                for idx, tail in s.terms:
                    a = mol.by_nr[idx[0]]
                    acc[(a.resname, a.aname)][tuple(tail)] += 1
        table, conflicts = {}, []
        for key, ctr in acc.items():
            table[key] = list(ctr.most_common(1)[0][0])
            if len(ctr) > 1:
                conflicts.append(f"{key[0]}:{key[1]} has {len(ctr)} "
                                 "position-restraint variants")
        guard = None
        for mol in self.molecules:
            for s in mol.sections:
                if s.name == "position_restraints":
                    guard = s.guard
        return table, conflicts, guard

    # -- pattern harvesting ----------------------------------------------
    def harvest(self) -> Dict[str, List[Pattern]]:
        """Residue-context patterns for the sections that must be transferred."""
        pats: Dict[Tuple, Pattern] = {}
        for mol in self.molecules:
            gres = set(mol.glycan_res_indices())
            for s in mol.sections:
                if s.name not in self.TRANSFERRED:
                    continue
                for idx, tail in s.terms:
                    ris = [mol.res_of_atom[i] for i in idx]
                    if any(r in gres for r in ris):
                        continue
                    anchor = min(ris)
                    offs = tuple(r - anchor for r in ris)
                    if max(offs) > 4:
                        continue          # cross-link: handled separately
                    names = tuple(mol.by_nr[i].aname for i in idx)
                    rns = tuple(sorted({(r - anchor, mol.residues[r][1])
                                        for r in ris}))
                    key = (s.name, s.guard, offs, names, rns, tuple(tail))
                    pats.setdefault(key, Pattern(s.name, s.guard, offs, names,
                                                 rns, tuple(tail)))
        out: Dict[str, List[Pattern]] = collections.defaultdict(list)
        for p in pats.values():
            out[p.section].append(p)
        return dict(out)

    def crosslinks(self) -> Dict[str, List]:
        """Protein-protein bonds spanning more than 4 residues (disulfides)."""
        out: Dict[str, List] = {}
        for mol in self.molecules:
            gres = set(mol.glycan_res_indices())
            res = []
            for s in mol.sections:
                if s.name != "bonds":
                    continue
                for idx, tail in s.terms:
                    ri, rj = mol.res_of_atom[idx[0]], mol.res_of_atom[idx[1]]
                    if ri in gres or rj in gres:
                        continue
                    if abs(ri - rj) > 4:
                        res.append((ri, mol.by_nr[idx[0]].aname,
                                    rj, mol.by_nr[idx[1]].aname,
                                    s.guard, tuple(tail)))
            out[mol.name] = res
        return out

    def link_patterns(self, mol_name: str, tree_i: int) -> List[Tuple]:
        """Terms joining protein and glycan, as ('P', name) / ('G', k, name)."""
        mol = self.by_name[mol_name]
        t = self.trees[mol_name][tree_i]
        tree_res = {ri: k for k, ri in enumerate(t.res_indices)}
        tree_atoms = {nr for ri in t.res_indices for nr in mol.res_atoms[ri]}
        out = []
        for s in mol.sections:
            if s.name in DERIVED_SECTIONS or s.name == "position_restraints":
                continue
            if SECTION_NATOMS.get(s.name, 2) is None:
                continue
            for idx, tail in s.terms:
                flags = [i in tree_atoms for i in idx]
                if not any(flags) or all(flags):
                    continue
                slots, ok = [], True
                for i, f in zip(idx, flags):
                    if f:
                        slots.append(("G", tree_res[mol.res_of_atom[i]],
                                      mol.by_nr[i].aname))
                    elif mol.res_of_atom[i] != t.site_res:
                        ok = False
                        break
                    else:
                        slots.append(("P", mol.by_nr[i].aname))
                if ok:
                    out.append((s.name, s.guard, slots, tuple(tail)))
        return out

    def tree_internal(self, mol_name: str, tree_i: int) -> List[Tuple]:
        """Terms entirely inside one glycan tree (reference atom numbers)."""
        mol = self.by_name[mol_name]
        t = self.trees[mol_name][tree_i]
        tree_atoms = {nr for ri in t.res_indices for nr in mol.res_atoms[ri]}
        out = []
        for s in mol.sections:
            if s.name in DERIVED_SECTIONS or s.name == "position_restraints":
                continue
            if SECTION_NATOMS.get(s.name, 2) is None:
                continue
            for idx, tail in s.terms:
                if all(i in tree_atoms for i in idx):
                    out.append((s.name, s.guard, idx, tuple(tail)))
        return out


# --------------------------------------------------------------------------
# target construction
# --------------------------------------------------------------------------

@dataclass
class SiteMap:
    ref_mol: str
    tree_i: int
    ref_res: int
    ref_resname: str
    ref_resnum: int
    site_atom: str
    tgt_res: Optional[int]
    tgt_resname: Optional[str]
    tgt_resnum: Optional[int]
    status: str
    composition: str                 # the glycan's code, e.g. FA2 or M5
    composition_detail: str = ""     # code plus monosaccharide counts


class TargetBuilder:
    """Build a target Molecule by transferring a reference parameterisation."""

    def __init__(self, ref: Reference, ref_mol_name: str,
                 target_residues: Sequence[Tuple[int, str]],
                 mol_name: str, log=print):
        self.ref = ref
        self.ref_mol = ref.by_name[ref_mol_name]
        self.ref_mol_name = ref_mol_name
        self.target_residues = list(target_residues)
        self.mol_name = mol_name
        self.log = log
        self.warnings: List[str] = []
        self.sites: List[SiteMap] = []

    # ---- alignment ------------------------------------------------------
    def align(self) -> None:
        ref_pres = self.ref_mol.protein_res_indices()
        a = self.ref_mol.sequence()
        b = "".join(AA3TO1[rn] for _, rn in self.target_residues)
        pairs, score = align_global(a, b)
        self.alignment = pairs
        self.ref2tgt: Dict[int, int] = {}
        self.tgt2ref: Dict[int, int] = {}
        ident = aligned = 0
        for x, y in pairs:
            if x is None or y is None:
                continue
            aligned += 1
            ident += (a[x] == b[y])
            self.ref2tgt[ref_pres[x]] = y
            self.tgt2ref[y] = ref_pres[x]
        self.identity = ident / aligned if aligned else 0.0
        self.aln_len, self.aln_score = aligned, score
        self.log(f"  [{self.mol_name}] aligned to {self.ref_mol_name}: "
                 f"{ident}/{aligned} identical ({100*self.identity:.2f}%), "
                 f"score {score:.0f}")

    def mutations(self) -> List[Tuple[int, str, int, str]]:
        out = []
        for ri, ti in sorted(self.ref2tgt.items()):
            rn = self.ref_mol.residues[ri]
            tn = self.target_residues[ti]
            if AA3TO1[rn[1]] != AA3TO1[tn[1]]:
                out.append((rn[0], rn[1], tn[0], tn[1]))
        return out

    # ---- atoms ----------------------------------------------------------
    def _template_for(self, tgt_i: int) -> Tuple[Molecule, int]:
        """Template residue for target residue `tgt_i`.

        The aligned reference residue is preferred when it is of the same type
        and carries no patch of its own, which preserves context-dependent
        variants (disulfide vs free CYS, HIS tautomer).  Otherwise the modal
        form of that residue type is used.
        """
        rn = self.target_residues[tgt_i][1]
        ref_ri = self.tgt2ref.get(tgt_i)
        if ref_ri is not None and self.ref_mol.residues[ref_ri][1] == rn:
            pres = self.ref_mol.protein_res_indices()
            patched = {t.site_res for t in self.ref.trees[self.ref_mol_name]}
            patched.update({pres[0], pres[-1]})
            if ref_ri not in patched:
                return self.ref_mol, ref_ri
        if rn not in self.ref.plain_templates:
            raise ValueError(
                f"{self.mol_name}: residue {rn} does not occur in the "
                "reference, so there is no template for it")
        mol_name, ri = self.ref.plain_templates[rn]
        return self.ref.by_name[mol_name], ri

    def build_atoms(self) -> None:
        self.atoms: List[Atom] = []
        self.res_atoms: List[List[int]] = []
        self.templates: List[Tuple[str, int]] = []
        n = 0
        last = len(self.target_residues) - 1
        glyc: Dict[int, List[str]] = {}
        for sm in self.sites:
            if sm.tgt_res is not None:
                glyc.setdefault(sm.tgt_res, []).append(sm.site_atom)

        for i, (resnum, rn) in enumerate(self.target_residues):
            tmol, tri = self._template_for(i)
            self.templates.append((tmol.name, tri))
            rec = {tmol.by_nr[x].aname: tmol.by_nr[x]
                   for x in tmol.res_atoms[tri]}
            names = [tmol.by_nr[x].aname for x in tmol.res_atoms[tri]]

            patches: List[ResiduePatch] = []
            if i == 0:
                patches.append(self.ref.patches.get(
                    ("nter", rn), self.ref.patches[("nter", "*")]))
            if i == last:
                patches.append(self.ref.patches.get(
                    ("cter", rn), self.ref.patches[("cter", "*")]))
            for at in glyc.get(i, []):
                key = ("glyc", f"{rn}:{at}")
                if key not in self.ref.patches:
                    raise ValueError(
                        f"the reference has no glycosylation patch for "
                        f"{rn}:{at}")
                patches.append(self.ref.patches[key])

            order = list(names)
            typ = {a: rec[a].typ for a in names}
            chg = {a: rec[a].charge for a in names}
            mas = {a: rec[a].mass for a in names}
            for p in patches:
                for a in p.removed:
                    if a in order:
                        order.remove(a)
                for a, ty, q, ms, prev in p.added:
                    if a in order:
                        continue
                    pos = order.index(prev) + 1 if prev in order else len(order)
                    order.insert(pos, a)
                    typ[a], chg[a], mas[a] = ty, q, ms
                for a, (ty, q) in p.changed.items():
                    if a in order:
                        typ[a], chg[a] = ty, q
                    else:
                        self.warnings.append(
                            f"{self.mol_name} {rn}{resnum}: patch touches "
                            f"atom {a}, which this residue does not have")

            ids = []
            for a in order:
                n += 1
                self.atoms.append(Atom(nr=n, typ=typ[a], resnr=resnum,
                                       resname=rn, aname=a, cgnr=n,
                                       charge=chg[a], mass=mas[a]))
                ids.append(n)
            self.res_atoms.append(ids)
        self.n_protein_atoms = n

    # ---- glycan grafting --------------------------------------------------
    def map_sites(self) -> None:
        self.sites = []
        for k, t in enumerate(self.ref.trees[self.ref_mol_name]):
            ref_rn = self.ref_mol.residues[t.site_res][1]
            ref_num = self.ref_mol.residues[t.site_res][0]
            tgt_i = self.ref2tgt.get(t.site_res)
            status, tgt_rn, tgt_num = "transferred", None, None
            if tgt_i is None:
                status = "lost: site aligned to a gap in the target"
            else:
                tgt_num, tgt_rn = self.target_residues[tgt_i]
                if tgt_rn != ref_rn:
                    status = (f"lost: residue type changed "
                              f"{ref_rn}{ref_num} -> {tgt_rn}{tgt_num}")
                    tgt_i = None
            self.sites.append(SiteMap(
                ref_mol=self.ref_mol_name, tree_i=k, ref_res=t.site_res,
                ref_resname=ref_rn, ref_resnum=ref_num,
                site_atom=t.site_atom_name, tgt_res=tgt_i,
                tgt_resname=tgt_rn, tgt_resnum=tgt_num, status=status,
                composition=t.code, composition_detail=t.summary()))

    def graft_glycans(self) -> None:
        self.glycan_blocks: List[Tuple[SiteMap, Dict[int, int], List[int]]] = []
        self.gly_res_atoms: List[List[int]] = []
        n = self.n_protein_atoms
        for sm in self.sites:
            if sm.tgt_res is None:
                continue
            t = self.ref.trees[sm.ref_mol][sm.tree_i]
            rmol = self.ref.by_name[sm.ref_mol]
            mapping: Dict[int, int] = {}
            res_ids = []
            for ri in t.res_indices:
                resnum, rn = rmol.residues[ri]
                ids = []
                for nr in rmol.res_atoms[ri]:
                    n += 1
                    a = rmol.by_nr[nr]
                    self.atoms.append(Atom(nr=n, typ=a.typ, resnr=resnum,
                                           resname=rn, aname=a.aname, cgnr=n,
                                           charge=a.charge, mass=a.mass))
                    mapping[nr] = n
                    ids.append(n)
                self.gly_res_atoms.append(ids)
                res_ids.append(len(self.gly_res_atoms) - 1)
            self.glycan_blocks.append((sm, mapping, res_ids))
        self.n_total_atoms = n

    # ---- bonded terms ------------------------------------------------------
    def chain_breaks(self) -> Set[int]:
        """Indices i where residues i and i+1 are not covalently joined.

        Detected from a jump in residue number, which is how a gap in a
        homology model or an experimental structure shows up.
        """
        return {i for i in range(len(self.target_residues) - 1)
                if self.target_residues[i + 1][0]
                != self.target_residues[i][0] + 1}

    @staticmethod
    def _canon(sec: str, idx: Tuple[int, ...]) -> Tuple[int, ...]:
        if sec in ("bonds", "pairs", "constraints"):
            return tuple(sorted(idx))
        if sec in ("angles", "dihedrals", "cmap"):
            return min(idx, idx[::-1])
        return idx

    def build_terms(self, patterns: Dict[str, List[Pattern]]) -> None:
        tr = self.target_residues
        nres = len(tr)
        brk = self.chain_breaks()
        if brk:
            self.warnings.append(
                f"{self.mol_name}: {len(brk)} chain break(s) after residue(s) "
                + ", ".join(str(tr[i][0]) for i in sorted(brk))
                + "; no bonded term is created across them")

        def spans_break(anchor: int, offs: Tuple[int, ...]) -> bool:
            return any(b in brk
                       for b in range(anchor + min(offs), anchor + max(offs)))

        name_of: Dict[Tuple[int, str], int] = {}
        for ri, ids in enumerate(self.res_atoms):
            for nr in ids:
                name_of[(ri, self.atoms[nr - 1].aname)] = nr

        functs = self.ref.functs()
        out: Dict[Tuple[str, Optional[str]], List] = collections.defaultdict(list)
        seen: Dict[Tuple[str, Optional[str]], set] = collections.defaultdict(set)
        self.fallback_terms = collections.Counter()

        def add(sec, guard, idx, tail):
            key = (sec, guard)
            c = self._canon(sec, tuple(idx))
            if c in seen[key]:
                return False
            seen[key].add(c)
            out[key].append((tuple(idx), list(tail)))
            return True

        # ---------- 1. bonds -------------------------------------------
        def instantiate(plist, loose_ok):
            exact: Dict[Tuple, Pattern] = {}
            loose: Dict[Tuple, Pattern] = {}
            for p in plist:
                exact.setdefault((p.offsets, p.names, p.resnames), p)
                loose.setdefault((p.offsets, p.names), p)
            made = []
            for anchor in range(nres):
                for (offs, names, rns), p in exact.items():
                    if anchor + max(offs) >= nres:
                        continue
                    if any(tr[anchor + o][1] != rn for o, rn in rns):
                        continue
                    if spans_break(anchor, offs):
                        continue
                    try:
                        idx = tuple(name_of[(anchor + o, nm)]
                                    for o, nm in zip(offs, names))
                    except KeyError:
                        continue
                    made.append((p, idx, False))
            if loose_ok:
                for anchor in range(nres):
                    for (offs, names), p in loose.items():
                        if max(offs) == min(offs):
                            continue          # intra-residue: exact only
                        if anchor + max(offs) >= nres:
                            continue
                        if spans_break(anchor, offs):
                            continue
                        try:
                            idx = tuple(name_of[(anchor + o, nm)]
                                        for o, nm in zip(offs, names))
                        except KeyError:
                            continue
                        made.append((p, idx, True))
            return made

        for p, idx, was_loose in instantiate(patterns.get("bonds", []), True):
            if add(p.section, p.guard, idx, p.tail) and was_loose:
                self.fallback_terms[("bonds", p.offsets, p.names)] += 1

        for ri, an_i, rj, an_j, guard, tail in \
                self.ref.crosslinks()[self.ref_mol_name]:
            ti, tj = self.ref2tgt.get(ri), self.ref2tgt.get(rj)
            if ti is None or tj is None:
                self.warnings.append(
                    f"{self.mol_name}: cross-link "
                    f"{self.ref_mol.residues[ri][1]}{self.ref_mol.residues[ri][0]}"
                    f"-{self.ref_mol.residues[rj][1]}{self.ref_mol.residues[rj][0]}"
                    " lost (a partner is unmapped)")
                continue
            try:
                idx = (name_of[(ti, an_i)], name_of[(tj, an_j)])
            except KeyError:
                self.warnings.append(
                    f"{self.mol_name}: cross-link atoms {an_i}/{an_j} are "
                    f"missing from target residues {tr[ti]}/{tr[tj]}")
                continue
            add("bonds", guard, idx, tail)

        # glycan bonds (internal and to the protein)
        for sm, mapping, res_ids in self.glycan_blocks:
            for sec, guard, idx, tail in \
                    self.ref.tree_internal(sm.ref_mol, sm.tree_i):
                if sec != "bonds":
                    continue
                add(sec, guard, tuple(mapping[i] for i in idx), tail)
            for sec, guard, slots, tail in \
                    self.ref.link_patterns(sm.ref_mol, sm.tree_i):
                if sec != "bonds":
                    continue
                idx = self._resolve_slots(slots, sm, res_ids, name_of)
                if idx is None:
                    self.warnings.append(
                        f"{self.mol_name}: the glycosidic bond at "
                        f"{sm.tgt_resname}{sm.tgt_resnum} could not be made")
                    continue
                add(sec, guard, idx, tail)

        # ---------- 2. angles, 1-4 pairs and proper dihedrals ----------
        bonds = [t[0] for (sec, _), terms in out.items() if sec == "bonds"
                 for t in terms]
        adj: Dict[int, Set[int]] = collections.defaultdict(set)
        for i, j in bonds:
            adj[i].add(j)
            adj[j].add(i)
        self.adjacency = adj

        angles = derive_angles(adj)
        propers = derive_propers(bonds, adj)
        pairs14 = derive_pairs(propers, bonds, angles)
        for a in angles:
            add("angles", None, a, functs.get("angles", ["5"]))
        for d in propers:
            add("dihedrals", None, d, functs["dihedrals_proper"])
        for p in pairs14:
            add("pairs", None, p, functs.get("pairs", ["1"]))

        # ---------- 3. impropers and CMAP (graph-validated) ------------
        def graph_ok(sec, tail, idx):
            if sec == "dihedrals" and tail and tail[0] == "2":
                # CHARMM improper: the first atom is bonded to the other three
                return all(x in adj[idx[0]] for x in idx[1:])
            if sec == "cmap":
                return all(idx[k + 1] in adj[idx[k]] for k in range(len(idx) - 1))
            return True

        for sec in ("dihedrals", "cmap"):
            plist = [p for p in patterns.get(sec, [])
                     if sec != "dihedrals" or (p.tail and p.tail[0] == "2")]
            for p, idx, was_loose in instantiate(plist, True):
                if not graph_ok(p.section, p.tail, idx):
                    continue
                if add(p.section, p.guard, idx, p.tail) and was_loose:
                    self.fallback_terms[(sec, p.offsets, p.names)] += 1

        for sm, mapping, res_ids in self.glycan_blocks:
            for sec, guard, idx, tail in \
                    self.ref.tree_internal(sm.ref_mol, sm.tree_i):
                if sec == "bonds" or sec in DERIVED_SECTIONS:
                    continue
                add(sec, guard, tuple(mapping[i] for i in idx), tail)
            for sec, guard, slots, tail in \
                    self.ref.link_patterns(sm.ref_mol, sm.tree_i):
                if sec == "bonds" or sec in DERIVED_SECTIONS:
                    continue
                idx = self._resolve_slots(slots, sm, res_ids, name_of)
                if idx is None or not graph_ok(sec, tail, idx):
                    continue
                add(sec, guard, idx, tail)

        # ---------- 4. position restraints ------------------------------
        table, conflicts, guard = self.ref.position_restraint_table()
        self.warnings.extend(conflicts)
        for a in self.atoms:
            tail = table.get((a.resname, a.aname))
            if tail is not None:
                add("position_restraints", guard, (a.nr,), tail)

        self.term_sections = out

    def _resolve_slots(self, slots, sm, res_ids, name_of):
        idx = []
        for s in slots:
            if s[0] == "P":
                nr = name_of.get((sm.tgt_res, s[1]))
                if nr is None:
                    return None
                idx.append(nr)
            else:
                _, lri, an = s
                hit = [nr for nr in self.gly_res_atoms[res_ids[lri]]
                       if self.atoms[nr - 1].aname == an]
                if not hit:
                    return None
                idx.append(hit[0])
        return tuple(idx)

    # ---- assembly ----------------------------------------------------------
    def molecule(self) -> Molecule:
        mol = Molecule(name=self.mol_name, nrexcl=self.ref_mol.nrexcl)
        mol.atoms = self.atoms
        headers = {}
        for s in self.ref_mol.sections:
            headers.setdefault(s.name, s.header)
        for (sec, guard), terms in self.term_sections.items():
            if sec in ("bonds", "pairs", "angles", "position_restraints"):
                terms.sort(key=lambda t: t[0])
            mol.sections.append(Section(sec, guard=guard,
                                        header=headers.get(sec, []),
                                        terms=terms))
        mol.index()
        return mol

    def run(self, patterns: Dict[str, List[Pattern]]) -> Molecule:
        self.align()
        self.map_sites()
        self.build_atoms()
        self.graft_glycans()
        self.build_terms(patterns)
        return self.molecule()


# --------------------------------------------------------------------------
# validation
# --------------------------------------------------------------------------

def section_counts(mol: Molecule) -> collections.Counter:
    c = collections.Counter()
    for s in mol.sections:
        if s.name == "dihedrals":
            pro, imp = 0, 0
            for _, tail in s.terms:
                if tail and tail[0] == "2":
                    imp += 1
                else:
                    pro += 1
            c["dihedrals (proper)"] += pro
            c["dihedrals (improper)"] += imp
        else:
            c[s.name] += len(s.terms)
    return c


def compare_topologies(ref: Molecule, tgt: Molecule) -> Dict[str, object]:
    cr, ct = section_counts(ref), section_counts(tgt)
    return {
        "atoms": (len(ref.atoms), len(tgt.atoms)),
        "charge": (sum(a.charge for a in ref.atoms),
                   sum(a.charge for a in tgt.atoms)),
        "sections": [(k, cr.get(k, 0), ct.get(k, 0))
                     for k in sorted(set(cr) | set(ct))],
    }


def diff_topologies(a: Molecule, b: Molecule) -> Dict[str, Tuple[int, int]]:
    """Exact term-by-term difference, for the round-trip self-test."""
    def sets(m):
        d = collections.defaultdict(set)
        for s in m.sections:
            for idx, tail in s.terms:
                nm = s.name
                if nm == "dihedrals":
                    nm = "dihedrals(imp)" if tail and tail[0] == "2" \
                        else "dihedrals(pro)"
                d[nm].add(TargetBuilder._canon(s.name, idx))
        return d
    A, B = sets(a), sets(b)
    return {k: (len(A.get(k, set()) - B.get(k, set())),
                len(B.get(k, set()) - A.get(k, set())))
            for k in sorted(set(A) | set(B))}


def check_topology(mol: Molecule) -> List[str]:
    """Self-consistency checks that do not need GROMACS."""
    problems: List[str] = []
    n = len(mol.atoms)
    nrs = {a.nr for a in mol.atoms}
    if nrs != set(range(1, n + 1)):
        problems.append("atom numbering is not a contiguous 1..N")

    for s in mol.sections:
        for idx, _ in s.terms:
            if any(i < 1 or i > n for i in idx):
                problems.append(f"[{s.name}] holds an index outside 1..{n}")
                break
            if len(set(idx)) != len(idx):
                problems.append(f"[{s.name}] repeats an atom in term {idx}")
                break

    bonded = set()
    for i, j in mol.bonds_of():
        bonded.add(i)
        bonded.add(j)
    orphans = sorted(nrs - bonded)
    if orphans:
        problems.append(f"{len(orphans)} atom(s) take part in no bond, "
                        f"first: {orphans[:5]}")

    adj = mol.adjacency()
    if nrs:
        start = min(nrs)
        seen, stack = {start}, [start]
        while stack:
            u = stack.pop()
            for v in adj.get(u, ()):
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        if len(seen) != n:
            problems.append(f"the molecule falls into more than one piece: "
                            f"{n - len(seen)} atom(s) outside the main one")

    tot = sum(a.charge for a in mol.atoms)
    if abs(tot - round(tot)) > 1e-4:
        problems.append(f"total charge {tot:.6f} is not an integer")
    return problems
