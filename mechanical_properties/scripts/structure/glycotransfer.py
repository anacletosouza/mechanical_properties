#!/usr/bin/env python3
"""
glycotransfer -- transfer a CHARMM-GUI glycoprotein parameterisation onto a
homologous structure that has none.

Given

  * a reference system that is already parameterised and glycosylated
    (GROMACS .itp files plus a coordinate file holding its glycans), and
  * a target structure of a homologue, protein only, with no topology,

this writes a complete topology and a complete coordinate file for the target.
Carried over: atom types, charges, bonds, improper dihedrals, CMAP terms,
position restraints, glycan ring dihedral restraints, disulfides, terminal
patches, glycosylation patches, and the glycans themselves.  Rebuilt from the
resulting bond graph: angles, 1-4 pairs and proper dihedrals.  Glycosylation
sites are matched by sequence alignment, not by residue number, so the two
constructs may be numbered differently.

Residue-level variants follow the reference and nothing else.  A cysteine
aligned to a reference cystine gets the cystine parameters and its SG-SG bond;
one aligned to a free cysteine gets the free-cysteine parameters, its HG1 and
no bond.

Acceptor side chains (ASN for N-glycans, SER/THR for O-glycans) are oriented
and the glycans packed by rigid-body Monte Carlo: one glycan is mobile while
the protein and every other glycan are fixed, repeated in sweeps until no
overlap is left.  The moving group's internal geometry never changes, so no
bond length or angle can be distorted by the search.

Example
-------
    python glycotransfer.py \
        --ref-itp    omicron/toppar/PRO{A,B,C}.itp \
        --ref-coords omicron/step5_input.gro \
        --target-pdb model_delta_all_down.pdb \
        --map A=PROA B=PROB C=PROC \
        --out-dir    delta_AA

Self-test (needs no target): rebuilds the reference from itself and checks
that every atom and every bonded term comes back identical.

    python glycotransfer.py --ref-itp ... --ref-coords ... --self-test
"""

from __future__ import annotations

import argparse
import collections
import math
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import gt_topology as T
import gt_geometry as G

__version__ = "1.2.0"

#: atom names shared by every residue type, whose geometry may be taken from
#: an aligned reference residue of a *different* type.  Side-chain names must
#: never be: HSD and ARG both have an "HD2", on entirely different atoms, so a
#: donor of the wrong type would place it metres from its bond.
BACKBONE = {"N", "HN", "CA", "HA", "HA1", "HA2", "C", "O",
            "OT1", "OT2", "HT1", "HT2", "HT3"}


# ==========================================================================
# reference loading
# ==========================================================================

def load_reference(itp_paths: Sequence[str], coord_path: str, log=print
                   ) -> Tuple[T.Reference, G.Frame, Dict[str, int]]:
    mols: List[T.Molecule] = []
    for p in itp_paths:
        got = T.parse_itp(p)
        if not got:
            raise ValueError(f"{p}: no [ moleculetype ] found")
        mols.extend(got)
    log(f"reference: {len(mols)} molecule(s) "
        + ", ".join(f"{m.name}({len(m.atoms)} atoms)" for m in mols))
    ref = T.Reference(mols)
    for n in ref.notes:
        log(f"  note: {n}")

    if not coord_path.endswith(".gro"):
        raise ValueError("--ref-coords must be a .gro file")
    frame = G.read_gro(coord_path)
    offsets, off = {}, 0
    for m in mols:
        offsets[m.name] = off
        n = len(m.atoms)
        seg_a, seg_r = frame.aname[off:off + n], frame.resname[off:off + n]
        bad = [(i, m.atoms[i].aname, seg_a[i]) for i in range(n)
               if m.atoms[i].aname != seg_a[i]
               or m.atoms[i].resname[:5] != seg_r[i][:5]]
        if bad:
            raise ValueError(
                f"{coord_path} does not match {m.name} at offset {off}: "
                f"{len(bad)} atom(s) differ, first {bad[0]}. The coordinate "
                "file must list the molecules in the order of the .itp files.")
        off += n
    log(f"reference coordinates: {len(frame.xyz)} atoms; the first {off} "
        "matched the topologies atom for atom")
    return ref, frame, offsets


def describe_reference(ref: T.Reference, log=print) -> None:
    xl = ref.crosslinks()
    for name, mol in ref.by_name.items():
        trees = ref.trees[name]
        nglyc = sum(1 for t in trees if t.detail.get("kind") == "N-linked")
        log(f"  {name}: {len(trees)} glycan(s) "
            f"({nglyc} N-linked, {len(trees)-nglyc} O-linked), "
            f"{sum(len(t.res_indices) for t in trees)} sugar residues, "
            f"{len(xl[name])} cross-link bond(s)")
        log("      glycans at: " + ", ".join(
            f"{mol.residues[t.site_res][1]}{mol.residues[t.site_res][0]}={t.code}"
            for t in sorted(trees, key=lambda x: mol.residues[x.site_res][0])))
    codes = collections.Counter(t.code for ts in ref.trees.values()
                                for t in ts)
    log("  glycan structures in the reference: "
        + ", ".join(f"{k} x{v}" for k, v in codes.most_common()))


# ==========================================================================
# target residue list
# ==========================================================================

def charmm_residues(pdb_chain, ref: T.Reference
                    ) -> Tuple[List[Tuple[int, str]], List[str]]:
    """Convert PDB residue names to the CHARMM names used by the reference."""
    variants = collections.Counter(
        rn for m in ref.molecules for _, rn in m.residues if rn in T.AA3TO1)
    notes, out = [], []
    for resnum, resname, _ in pdb_chain:
        rn = resname
        if rn in T.PDB_TO_CHARMM_RESNAME:
            cands = T.PDB_TO_CHARMM_RESNAME[rn]
            pick = max(cands, key=lambda c: variants.get(c, 0))
            if variants.get(pick, 0) == 0:
                raise ValueError(
                    f"residue {rn}{resnum}: none of {cands} occurs in the "
                    "reference, so there is no template for it")
            if rn != pick:
                notes.append(f"{rn}->{pick}")
            rn = pick
        if rn not in T.AA3TO1:
            raise ValueError(
                f"residue {rn}{resnum} of the target is not a protein residue "
                "this transfer understands")
        out.append((resnum, rn))
    if notes:
        notes = [f"{k} ({v} residues)"
                 for k, v in collections.Counter(notes).most_common()]
    return out, notes


def alias_pdb_atoms(resname: str, atoms: Dict[str, np.ndarray]
                    ) -> Dict[str, np.ndarray]:
    per = T.PDB_TO_CHARMM_ATOM.get(resname, {})
    univ = T.PDB_TO_CHARMM_ATOM.get("*", {})
    return {per.get(k, univ.get(k, k)): v for k, v in atoms.items()}


# ==========================================================================
# coordinate reconstruction
# ==========================================================================

@dataclass
class ChainBuild:
    chain: str
    mol_name: str
    builder: "T.TargetBuilder"
    mol: T.Molecule
    xyz: np.ndarray
    placed: np.ndarray
    rebuilt_heavy: List[str] = field(default_factory=list)
    unplaced: List[str] = field(default_factory=list)


def residue_adjacency(mol: T.Molecule, ri: int, full: Dict[int, Set[int]],
                      tag_neighbours: bool = True) -> Dict[str, List[str]]:
    """Bond graph of residue `ri`, optionally with tagged neighbours.

    `full` is the molecule's cached adjacency; rebuilding it per residue would
    dominate the run time on a system of this size.
    """
    adj: Dict[str, Set[str]] = collections.defaultdict(set)
    core = set(mol.res_atoms[ri])
    shell = set(core)
    if tag_neighbours:
        for _ in range(2):
            shell |= {v for u in shell for v in full.get(u, ())}

    def tag(nr):
        a = mol.by_nr[nr]
        return a.aname if nr in core \
            else f"{a.aname}@{mol.res_of_atom[nr] - ri}"

    for u in shell:
        for v in full.get(u, ()):
            if v in shell:
                adj[tag(u)].add(tag(v))
                adj[tag(v)].add(tag(u))
    return {k: sorted(v) for k, v in adj.items()}


def donor_coords(gsrc: G.GeometrySource, mol_name: str, ri: int,
                 tag_neighbours: bool = True) -> Dict[str, np.ndarray]:
    mol = gsrc.mol[mol_name]
    core = set(mol.res_atoms[ri])
    full = gsrc.adj[mol_name]
    shell = set(core)
    if tag_neighbours:
        for _ in range(2):
            shell |= {v for u in shell for v in full.get(u, ())}
    out = {}
    for nr in shell:
        a = mol.by_nr[nr]
        key = a.aname if nr in core \
            else f"{a.aname}@{mol.res_of_atom[nr] - ri}"
        out[key] = gsrc.xyz(mol_name, nr)
    return out


def place_protein(cb: ChainBuild, pdb_chain, ref: T.Reference,
                  gsrc: G.GeometrySource, log=print) -> None:
    """Fill in every protein atom of one chain."""
    tb = cb.builder
    ref_mol = tb.ref_mol
    pres = ref_mol.protein_res_indices()
    nter_ref, cter_ref = pres[0], pres[-1]
    glyco_ref = {t.site_res for t in ref.trees[tb.ref_mol_name]}
    pdb_by_num = {r[0]: r for r in pdb_chain}
    n_from_pdb = 0

    for i, (resnum, rn) in enumerate(tb.target_residues):
        ids = tb.res_atoms[i]
        names = [cb.mol.atoms[nr - 1].aname for nr in ids]
        pdb_atoms = alias_pdb_atoms(pdb_by_num[resnum][1],
                                    pdb_by_num[resnum][2])
        placed: Dict[str, np.ndarray] = {}
        for nm in names:
            if nm in pdb_atoms:
                placed[nm] = pdb_atoms[nm]
                n_from_pdb += 1
        for off in (-1, 1):
            j = i + off
            if 0 <= j < len(tb.target_residues):
                for nr in tb.res_atoms[j]:
                    if cb.placed[nr - 1]:
                        a = cb.mol.atoms[nr - 1]
                        placed[f"{a.aname}@{off}"] = cb.xyz[nr - 1]

        # Donor order.  A donor whose residue type differs from the target's
        # may supply backbone atoms only; its side-chain names mean something
        # else entirely and would place atoms off their bonds.
        donors: List[Tuple[str, int, bool, Optional[Set[str]]]] = []

        def add_donor(mol_name, dri, tagged):
            same = gsrc.mol[mol_name].residues[dri][1] == rn
            donors.append((mol_name, dri, tagged, None if same else BACKBONE))

        ref_ri = tb.tgt2ref.get(i)
        if ref_ri is not None:
            add_donor(tb.ref_mol_name, ref_ri, True)
        tmol_name, tri = tb.templates[i]
        add_donor(tmol_name, tri, False)
        if i == 0:
            add_donor(tb.ref_mol_name, nter_ref, True)
        if i == len(tb.target_residues) - 1:
            add_donor(tb.ref_mol_name, cter_ref, True)
        for gr in sorted(glyco_ref):
            if ref_mol.residues[gr][1] == rn:
                add_donor(tb.ref_mol_name, gr, True)
                break

        coords = placed
        for dmol, dri, tagged, restrict in donors:
            if all(nm in coords for nm in names):
                break
            dco = donor_coords(gsrc, dmol, dri, tagged)
            dadj = residue_adjacency(gsrc.mol[dmol], dri, gsrc.adj[dmol],
                                     tagged)
            if restrict is not None:
                dco = {k: v for k, v in dco.items()
                       if "@" in k or k in restrict}
                dadj = {k: [x for x in v if x in dco]
                        for k, v in dadj.items() if k in dco}
            coords, _ = G.build_missing_atoms(names, coords, dco, dadj)

        for nr, nm in zip(ids, names):
            if nm in coords:
                cb.xyz[nr - 1] = coords[nm]
                cb.placed[nr - 1] = True
                if nm not in pdb_atoms and G.element_of(nm) != "H":
                    cb.rebuilt_heavy.append(f"{rn}{resnum}:{nm}")
            else:
                cb.unplaced.append(f"{rn}{resnum}:{nm}")

    nb = int(cb.placed[:tb.n_protein_atoms].sum())
    log(f"  [{cb.chain}] {n_from_pdb} atoms taken from the PDB, "
        f"{nb - n_from_pdb} rebuilt ({len(cb.rebuilt_heavy)} of them heavy)"
        + (f", {len(cb.unplaced)} UNPLACED" if cb.unplaced else ""))


# ==========================================================================
# the whole assembly as one indexed coordinate set
# ==========================================================================

@dataclass
class Assembly:
    atoms: List[T.Atom]
    xyz: np.ndarray
    placed: np.ndarray
    chain_of: List[str]
    offset: Dict[str, int]
    adj: Dict[int, Set[int]]
    heavy: np.ndarray
    radii: np.ndarray


def radii_for(atoms: Sequence[T.Atom]) -> np.ndarray:
    return np.array([G.VDW_NM.get(G.element_of(a.aname, a.mass),
                                  G.DEFAULT_VDW_NM) for a in atoms])


def build_assembly(builds: Sequence[ChainBuild]) -> Assembly:
    atoms: List[T.Atom] = []
    chain_of: List[str] = []
    offset: Dict[str, int] = {}
    adj: Dict[int, Set[int]] = collections.defaultdict(set)
    for cb in builds:
        off = len(atoms)
        offset[cb.chain] = off
        atoms.extend(cb.mol.atoms)
        chain_of.extend([cb.chain] * len(cb.mol.atoms))
        for i, j in cb.mol.bonds_of():
            a, b = off + i - 1, off + j - 1
            adj[a].add(b)
            adj[b].add(a)
    return Assembly(
        atoms=atoms,
        xyz=np.concatenate([cb.xyz for cb in builds]),
        placed=np.concatenate([cb.placed for cb in builds]),
        chain_of=chain_of, offset=offset, adj=adj,
        heavy=np.array([G.element_of(a.aname, a.mass) != "H" for a in atoms]),
        radii=radii_for(atoms))


# ==========================================================================
# rigid-body Monte Carlo packing
# ==========================================================================

@dataclass
class SiteReport:
    chain: str
    residue: str
    attach: str
    composition: str
    cos_before: float = 0.0
    cos_after: float = 0.0
    clash_before: float = 0.0
    clash_after: float = 0.0
    n_clash_before: int = 0
    n_clash_after: int = 0
    chi_shift: List[float] = field(default_factory=list)
    link_shift: float = 0.0
    moved: bool = False
    fit_rmsd: float = 0.0
    min_contact_before: float = 0.0
    min_contact: float = 0.0


@dataclass
class PackSite:
    chain: str
    tag: str
    attach: str
    composition: str
    sg: "G.SiteGeometry"
    frame_names: List[str]
    Pref: np.ndarray
    gref: np.ndarray
    gl_idx: np.ndarray
    gl_heavy: np.ndarray
    gl_rad: np.ndarray
    gl_far: np.ndarray
    side_names: List[str]
    nr_of: Dict[str, int]
    coords0: Dict[str, np.ndarray]
    moving: np.ndarray
    excluded: np.ndarray
    n_out: np.ndarray
    state: np.ndarray
    # explicit short-range pairs the group exclusion would otherwise hide:
    # a moving atom and a nearby fixed atom more than three bonds apart.
    pair_mov: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    pair_fix: np.ndarray = field(default_factory=lambda: np.zeros(0, int))
    mov_rad: np.ndarray = field(default_factory=lambda: np.zeros(0))

    def place(self, cc: Dict[str, np.ndarray], link: float
              ) -> Tuple[np.ndarray, float]:
        """Put the rigid glycan on the current acceptor frame."""
        Q = np.array([cc[nm] for nm in self.frame_names])
        R, t, rms = G.kabsch(self.Pref, Q)
        gg = self.gref @ R + t
        if abs(link) > 1e-12:
            gg = G.rotate_about_axis(
                gg, cc[self.frame_names[-1]],
                cc[self.frame_names[-1]] - cc[self.frame_names[-2]], link)
        return gg, rms


def prepare_sites(builds: Sequence[ChainBuild], asm: Assembly,
                  ref: T.Reference, gsrc: G.GeometrySource,
                  log=print) -> List[PackSite]:
    prot_mask = asm.placed & asm.heavy
    prot_xyz = asm.xyz[prot_mask]
    centre = prot_xyz.mean(0)
    tree = cKDTree(prot_xyz)
    sites: List[PackSite] = []

    for cb in builds:
        tb = cb.builder
        off = asm.offset[cb.chain]
        for sm, mapping, _ in tb.glycan_blocks:
            i = sm.tgt_res
            names = [cb.mol.atoms[nr - 1].aname for nr in tb.res_atoms[i]]
            nr_of = {cb.mol.atoms[nr - 1].aname: off + nr - 1
                     for nr in tb.res_atoms[i]}
            coords0 = {nm: asm.xyz[nr_of[nm]].copy() for nm in names}
            tag = f"{sm.tgt_resname}{sm.tgt_resnum}"

            rres = ref.trees[sm.ref_mol][sm.tree_i]
            radj = residue_adjacency(gsrc.mol[sm.ref_mol], rres.site_res,
                                     gsrc.adj[sm.ref_mol], False)
            sg = G.side_chain_torsions(names, radj, sm.site_atom, tag)
            if sg is None:
                raise ValueError(f"{tag}: no bond path from CA to "
                                 f"{sm.site_atom}")
            frame_names = sg.path[-3:]
            site_ref = gsrc.residue_atoms(sm.ref_mol, rres.site_res)
            Pref = np.array([gsrc.xyz(sm.ref_mol, site_ref[nm])
                             for nm in frame_names])

            gl_ref_nr = sorted(mapping)
            gl_idx = np.array([off + mapping[k] - 1 for k in gl_ref_nr])
            gref = np.array([gsrc.xyz(sm.ref_mol, k) for k in gl_ref_nr])
            root_atoms = set(gsrc.mol[sm.ref_mol].res_atoms[rres.res_indices[0]])
            gl_far = np.array([k not in root_atoms for k in gl_ref_nr])

            side_names = [a for a in sg.moving[sg.torsions[0]] if a in nr_of]
            side_idx = np.array([nr_of[a] for a in side_names], dtype=int) \
                if side_names else np.zeros(0, int)
            moving = np.concatenate([gl_idx, side_idx]).astype(int)
            excluded = np.array(
                sorted(G.exclusion_set(asm.adj, set(moving.tolist()), 3)),
                dtype=int)

            # The group exclusion drops every atom within three bonds of *any*
            # moving atom, which also hides genuine 1-5 and longer contacts --
            # the amide OD1 against the backbone N of its own residue, for
            # instance.  Recover those pair by pair.
            mov_set = set(moving.tolist())
            pm, pf = [], []
            for pos, gi in enumerate(moving):
                own = G.exclusion_set(asm.adj, {int(gi)}, 3) | {int(gi)}
                for fx in excluded:
                    if int(fx) in own or int(fx) in mov_set:
                        continue
                    if not asm.heavy[gi] or not asm.heavy[fx]:
                        continue
                    pm.append(pos)
                    pf.append(int(fx))

            n_out = G.outward_normal(coords0[sm.site_atom], prot_xyz, tree,
                                     fallback_centre=centre)
            sites.append(PackSite(
                chain=cb.chain, tag=tag, attach=sm.site_atom,
                composition=sm.composition, sg=sg, frame_names=frame_names,
                Pref=Pref, gref=gref, gl_idx=gl_idx,
                gl_heavy=asm.heavy[gl_idx], gl_rad=asm.radii[gl_idx],
                gl_far=gl_far, side_names=side_names, nr_of=nr_of,
                coords0=coords0, moving=moving, excluded=excluded,
                n_out=n_out, state=np.zeros(len(sg.torsions) + 1),
                pair_mov=np.array(pm, dtype=int),
                pair_fix=np.array(pf, dtype=int),
                mov_rad=asm.radii[moving]))
    log(f"  {len(sites)} site(s); "
        f"{sum(len(s.sg.torsions) for s in sites)} acceptor torsion(s) plus "
        f"{len(sites)} glycosidic torsion(s) in the search")
    return sites


def pack_glycans(asm: Assembly, sites: Sequence[PackSite],
                 cos_cut: float = 0.34, w_out: float = 0.5,
                 sweeps: int = 6, steps: int = 400, seed: int = 20251217,
                 local_radius: float = 4.0, reorient: bool = True,
                 tolerance: float = 0.80, log=print
                 ) -> Tuple[List[SiteReport], List[Tuple[int, float, int]]]:
    """Rigid-body Monte Carlo packing of the grafted glycans.

    One glycan is mobile at a time while the protein and every other glycan
    are fixed.  The moving group is the glycan tree plus the acceptor side
    chain from CB outwards; its internal geometry never changes, so the search
    runs over the acceptor torsions and the glycosidic torsion only and cannot
    distort a bond length or an angle.  Sites are revisited in sweeps until no
    overlap is left, so each glycan ends up placed against the others as they
    finally stand rather than as they started.
    """
    rng = np.random.default_rng(seed)
    reports = {(s.chain, s.tag): SiteReport(
        chain=s.chain, residue=s.tag, attach=s.attach,
        composition=s.composition) for s in sites}

    for s in sites:
        gg, rms = s.place(s.coords0, 0.0)
        asm.xyz[s.gl_idx] = gg
        asm.placed[s.gl_idx] = True
        reports[(s.chain, s.tag)].fit_rmsd = rms

    gmap_cache: Dict[int, np.ndarray] = {}

    def local_env(s: PackSite) -> G.Environment:
        """Heavy atoms near the site, minus the moving group and its 1-4s."""
        sel = asm.placed & asm.heavy
        gmap = np.nonzero(sel)[0]
        tree = cKDTree(asm.xyz[sel])
        cand = gmap[np.array(tree.query_ball_point(
            asm.xyz[s.nr_of[s.attach]], local_radius), dtype=int)]
        drop = np.zeros(len(asm.atoms), bool)
        drop[s.moving] = True
        if len(s.excluded):
            drop[s.excluded] = True
        keep = cand[~drop[cand]]
        return G.Environment(asm.xyz[keep], asm.radii[keep])

    history: List[Tuple[int, float, int]] = []
    for sweep in range(sweeps):
        order = rng.permutation(len(sites))
        total_clash, total_n = 0.0, 0
        for si in order:
            s = sites[si]
            rep = reports[(s.chain, s.tag)]
            env = local_env(s)
            n_chi = len(s.sg.torsions)
            hv = s.gl_heavy
            far_hv = s.gl_heavy & s.gl_far
            side_hv = np.array([G.element_of(n) != "H" for n in s.side_names],
                               bool) if s.side_names else np.zeros(0, bool)
            side_rad = np.array([G.VDW_NM.get(G.element_of(n), 0.17)
                                 for n in s.side_names]) \
                if s.side_names else np.zeros(0)

            def decompose(state):
                chi = state[:n_chi] if reorient else np.zeros(n_chi)
                cc = G.apply_torsions(s.coords0, s.sg, chi)
                gg, _ = s.place(cc, float(state[-1]))
                return cc, gg

            def clash_of(state):
                cc, gg = decompose(state)
                c = env.clash(gg[hv], s.gl_rad[hv], tolerance=tolerance)
                if len(s.side_names):
                    P = np.array([cc[n] for n in s.side_names])
                    c += env.clash(P[side_hv], side_rad[side_hv],
                                   tolerance=tolerance)
                    c += G.pair_clash(gg[far_hv], s.gl_rad[far_hv],
                                      P[side_hv], side_rad[side_hv],
                                      tolerance=tolerance)
                    allmov = np.concatenate([gg, P])
                else:
                    allmov = gg
                if len(s.pair_mov):
                    d = np.linalg.norm(allmov[s.pair_mov]
                                       - asm.xyz[s.pair_fix], axis=1)
                    rs = (s.mov_rad[s.pair_mov]
                          + asm.radii[s.pair_fix]) * tolerance
                    c += float(np.sum(np.clip(rs - d, 0.0, None) ** 2))
                return c

            def energy(state):
                cc, _ = decompose(state)
                v = cc[s.attach] - cc[s.sg.path[-2]]
                v = v / np.linalg.norm(v)
                return clash_of(state) \
                    + w_out * max(0.0, cos_cut - float(np.dot(v, s.n_out)))

            if sweep == 0:
                cc0, gg0 = decompose(s.state)
                v0 = cc0[s.attach] - cc0[s.sg.path[-2]]
                v0 = v0 / np.linalg.norm(v0)
                rep.cos_before = float(np.dot(v0, s.n_out))
                rep.clash_before = clash_of(s.state)
                rep.n_clash_before, rep.min_contact_before = G.count_clashes(
                    gg0[hv], s.gl_rad[hv], env, tolerance=tolerance)

            if clash_of(s.state) > 0.0:
                e_now = energy(s.state)
                best, e_best, _, _ = G.anneal(
                    energy, s.state, steps, rng,
                    sigma_hi=math.radians(60.0), sigma_lo=math.radians(5.0),
                    t_hi=0.05, t_lo=5e-4, stop_at=0.0, clash_of=clash_of)
                if e_best < e_now:
                    s.state = best
                    rep.moved = True

            cc, gg = decompose(s.state)
            for nm in s.side_names:
                asm.xyz[s.nr_of[nm]] = cc[nm]
            asm.xyz[s.gl_idx] = gg

            c = clash_of(s.state)
            n, m = G.count_clashes(gg[hv], s.gl_rad[hv], env,
                                   tolerance=tolerance)
            total_clash += c
            total_n += n
            rep.clash_after, rep.n_clash_after, rep.min_contact = c, n, m
            v = cc[s.attach] - cc[s.sg.path[-2]]
            v = v / np.linalg.norm(v)
            rep.cos_after = float(np.dot(v, s.n_out))
            rep.chi_shift = [math.degrees(x) for x in s.state[:n_chi]]
            rep.link_shift = math.degrees(s.state[-1])

        history.append((sweep + 1, total_clash, total_n))
        log(f"  sweep {sweep+1}: total overlap {total_clash:.5f} nm^2 over "
            f"{total_n} clashing heavy-atom pair(s)")
        if total_n == 0:
            log("  no overlap left; stopping")
            break
    else:
        log("  sweep limit reached with overlap still present")
    return [reports[(s.chain, s.tag)] for s in sites], history


# ==========================================================================
# geometry validation
# ==========================================================================

def validate_geometry(asm: Assembly, builds: Sequence[ChainBuild],
                      ref: T.Reference, gsrc: G.GeometrySource,
                      tolerance: float = 0.80, log=print) -> Dict[str, object]:
    """Compare the built geometry with the reference and look for clashes."""
    out: Dict[str, object] = {}

    # --- bond lengths, per chain, against the reference distribution ----
    def bond_lengths(mol, xyz, off):
        b = np.array(mol.bonds_of()) - 1 + off
        return np.linalg.norm(xyz[b[:, 0]] - xyz[b[:, 1]], axis=1), b

    ref_all = []
    for name, m in ref.by_name.items():
        o = gsrc.offsets[name]
        b = np.array(m.bonds_of()) - 1 + o
        ref_all.append(np.linalg.norm(gsrc.frame.xyz[b[:, 0]]
                                      - gsrc.frame.xyz[b[:, 1]], axis=1))
    ref_len = np.concatenate(ref_all)

    tgt_all, worst = [], []
    for cb in builds:
        L, b = bond_lengths(cb.mol, asm.xyz, asm.offset[cb.chain])
        tgt_all.append(L)
        bad = np.argsort(-L)[:5]
        for k in bad:
            i, j = b[k]
            worst.append((float(L[k]), cb.chain,
                          f"{asm.atoms[i].resname}{asm.atoms[i].resnr}:"
                          f"{asm.atoms[i].aname}",
                          f"{asm.atoms[j].resname}{asm.atoms[j].resnr}:"
                          f"{asm.atoms[j].aname}"))
    tgt_len = np.concatenate(tgt_all)
    worst.sort(reverse=True)
    out["bond_ref"] = (float(ref_len.mean()), float(ref_len.std()),
                       float(ref_len.min()), float(ref_len.max()))
    out["bond_tgt"] = (float(tgt_len.mean()), float(tgt_len.std()),
                       float(tgt_len.min()), float(tgt_len.max()))
    out["bond_worst"] = worst[:8]
    log(f"  bond lengths  reference {ref_len.mean()*10:.3f} +- "
        f"{ref_len.std()*10:.3f} A (max {ref_len.max()*10:.2f})")
    log(f"                target    {tgt_len.mean()*10:.3f} +- "
        f"{tgt_len.std()*10:.3f} A (max {tgt_len.max()*10:.2f})")
    for L, ch, a, b_ in worst[:4]:
        log(f"      longest: {ch} {a} - {b_}  {L*10:.2f} A")

    # --- disulfides ----------------------------------------------------
    ss = []
    for cb in builds:
        off = asm.offset[cb.chain]
        for i, j in cb.mol.bonds_of():
            ai, aj = cb.mol.atoms[i - 1], cb.mol.atoms[j - 1]
            if ai.aname == "SG" and aj.aname == "SG":
                d = np.linalg.norm(asm.xyz[off + i - 1] - asm.xyz[off + j - 1])
                ss.append((cb.chain, ai.resnr, aj.resnr, float(d)))
    out["disulfides"] = ss
    if ss:
        d = np.array([x[3] for x in ss])
        log(f"  disulfides: {len(ss)} bond(s), SG-SG "
            f"{d.mean()*10:.2f} +- {d.std()*10:.2f} A "
            f"(range {d.min()*10:.2f}-{d.max()*10:.2f})")
    cys = collections.Counter()
    for cb in builds:
        for ri, (_, rn) in enumerate(cb.mol.residues):
            if rn == "CYS":
                has_hg = any(cb.mol.by_nr[x].aname == "HG1"
                             for x in cb.mol.res_atoms[ri])
                cys["free cysteine" if has_hg else "cystine"] += 1
    out["cys"] = dict(cys)
    log("  cysteines: " + ", ".join(f"{v} {k}" for k, v in cys.items()))

    # --- non-bonded clashes over the whole assembly ---------------------
    # 1-2, 1-3 and 1-4 partners, read straight off the topology sections
    excl: Set[Tuple[int, int]] = set()
    for cb in builds:
        off = asm.offset[cb.chain]
        for s in cb.mol.sections:
            if s.name not in ("bonds", "angles", "pairs"):
                continue
            for idx, _ in s.terms:
                i, j = idx[0] + off - 1, idx[-1] + off - 1
                excl.add((i, j) if i < j else (j, i))

    sel = asm.placed & asm.heavy
    gmap = np.nonzero(sel)[0]
    tree = cKDTree(asm.xyz[sel])
    pairs = tree.query_pairs(r=0.35, output_type="ndarray")
    gi, gj = gmap[pairs[:, 0]], gmap[pairs[:, 1]]
    lo = np.minimum(gi, gj)
    hi = np.maximum(gi, gj)
    keep = np.fromiter(((int(x), int(y)) not in excl for x, y in zip(lo, hi)),
                       bool, len(gi))
    d = np.linalg.norm(asm.xyz[gi] - asm.xyz[gj], axis=1)
    rsum = (asm.radii[gi] + asm.radii[gj]) * tolerance
    bad = keep & (d < rsum)
    out["n_clash"] = int(bad.sum())
    out["min_nb"] = float(d[keep].min()) if keep.any() else float("nan")
    log(f"  non-bonded heavy-atom clashes in the whole assembly: "
        f"{int(bad.sum())} pair(s) closer than {tolerance:.2f} x vdW; "
        f"closest non-bonded contact {out['min_nb']*10:.2f} A")
    if bad.any():
        ordr = np.argsort(d[bad])[:6]
        ii, jj = gi[bad][ordr], gj[bad][ordr]
        for a, b_ in zip(ii, jj):
            log(f"      {asm.chain_of[a]} "
                f"{asm.atoms[a].resname}{asm.atoms[a].resnr}:"
                f"{asm.atoms[a].aname} -- {asm.chain_of[b_]} "
                f"{asm.atoms[b_].resname}{asm.atoms[b_].resnr}:"
                f"{asm.atoms[b_].aname}  "
                f"{np.linalg.norm(asm.xyz[a]-asm.xyz[b_])*10:.2f} A")
    return out


# ==========================================================================
# output
# ==========================================================================

def write_top(path: str, mol_names: Sequence[str], ff_include: str,
              system: str) -> None:
    with open(path, "w") as fh:
        fh.write(f"; written by glycotransfer {__version__}\n\n")
        fh.write(f'#include "{ff_include}"\n\n')
        for n in mol_names:
            fh.write(f'#include "toppar/{n}.itp"\n'
                     f"#ifdef POSRES_{n[-1]}\n"
                     f'#include "toppar/{n}_posre.itp"\n#endif\n\n')
        fh.write(f"[ system ]\n{system}\n\n[ molecules ]\n; Compound\t#mols\n")
        for n in mol_names:
            fh.write(f"{n}\t1\n")


def write_mdp(dirname: str) -> List[str]:
    common = (
        "integrator              = steep\n"
        "emtol                   = 100.0\n"
        "nsteps                  = 50000\n"
        "nstlist                 = 10\n"
        "cutoff-scheme           = Verlet\n"
        "rlist                   = 1.2\n"
        "coulombtype             = PME\n"
        "rcoulomb                = 1.2\n"
        "vdwtype                 = cutoff\n"
        "vdw-modifier            = force-switch\n"
        "rvdw_switch             = 1.0\n"
        "rvdw                    = 1.2\n"
        "constraints             = h-bonds\n")
    out = []
    p = os.path.join(dirname, "em_restrained.mdp")
    with open(p, "w") as fh:
        fh.write("; stage 1: relax the grafted glycans and the rebuilt\n"
                 "; hydrogens with the protein heavy atoms held in place.\n"
                 "define                  = -DPOSRES -DDIHRES "
                 "-DPOSRES_FC_BB=4000.0 -DPOSRES_FC_SC=2000.0 "
                 "-DDIHRES_FC=1000.0\n" + common)
    out.append(p)
    p = os.path.join(dirname, "em_free.mdp")
    with open(p, "w") as fh:
        fh.write("; stage 2: unrestrained minimisation of the whole system.\n"
                 + common)
    out.append(p)
    return out


# ==========================================================================
# self-test
# ==========================================================================

def self_test(ref: T.Reference, patterns, log=print) -> bool:
    log("\n== self-test: rebuilding the reference from itself ==")
    ok = True
    for name, rm in ref.by_name.items():
        tgt = [rm.residues[i] for i in rm.protein_res_indices()]
        tb = T.TargetBuilder(ref, name, tgt, name, log=lambda *a: None)
        new = tb.run(patterns)
        same = (len(new.atoms) == len(rm.atoms)) and all(
            (a.typ, a.resnr, a.resname, a.aname, round(a.charge, 6), a.mass)
            == (b.typ, b.resnr, b.resname, b.aname, round(b.charge, 6), b.mass)
            for a, b in zip(new.atoms, rm.atoms))
        diff = {k: v for k, v in T.diff_topologies(rm, new).items()
                if v != (0, 0)}
        ok &= same and not diff
        log(f"  {name}: atoms {'identical' if same else 'DIFFER'}; "
            + ("every bonded term identical" if not diff
               else f"differences {diff}"))
    log(f"  self-test: {'PASS' if ok else 'FAIL'}")
    return ok


# ==========================================================================
# main
# ==========================================================================

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="glycotransfer",
        description="Transfer a CHARMM-GUI glycoprotein parameterisation onto "
                    "a homologous structure.")
    ap.add_argument("--ref-itp", nargs="+", required=True,
                    help="reference .itp file(s), in the order they appear in "
                         "the reference coordinate file")
    ap.add_argument("--ref-coords", required=True,
                    help="reference coordinates (.gro) holding the glycans")
    ap.add_argument("--target-pdb", help="target structure, protein only")
    ap.add_argument("--map", nargs="+", metavar="CHAIN=MOL",
                    help="reference molecule for each target chain, "
                         "e.g. A=PROA B=PROB C=PROC")
    ap.add_argument("--out-dir", default="transferred")
    ap.add_argument("--ff-include", default="toppar/forcefield.itp")
    ap.add_argument("--system-name", default=None)
    ap.add_argument("--no-reorient", action="store_true",
                    help="freeze the acceptor torsions; move only the "
                         "glycosidic torsion")
    ap.add_argument("--cos-cut", type=float, default=0.34,
                    help="cosine of the widest acceptor/outward angle still "
                         "counted as outward (default 0.34, about 70 deg)")
    ap.add_argument("--mc-sweeps", type=int, default=6)
    ap.add_argument("--mc-steps", type=int, default=400,
                    help="Monte Carlo steps per site per sweep")
    ap.add_argument("--mc-seed", type=int, default=20251217)
    ap.add_argument("--clash-tolerance", type=float, default=0.80,
                    help="fraction of the vdW radius sum below which a "
                         "heavy-atom contact counts as overlap")
    ap.add_argument("--local-radius", type=float, default=4.0,
                    help="radius in nm of the environment built around each "
                         "site for the clash term")
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--version", action="version", version=__version__)
    a = ap.parse_args(argv)

    t0 = time.time()
    lines: List[str] = []

    def log(msg=""):
        print(msg, flush=True)
        lines.append(str(msg))

    log(f"glycotransfer {__version__}")
    ref, frame, offsets = load_reference(a.ref_itp, a.ref_coords, log)
    describe_reference(ref, log)
    patterns = ref.harvest()
    log("patterns harvested: "
        + ", ".join(f"{k}={len(v)}" for k, v in sorted(patterns.items())))

    if a.self_test:
        return 0 if self_test(ref, patterns, log) else 1
    if not a.target_pdb or not a.map:
        ap.error("--target-pdb and --map are required unless --self-test")

    pairs = []
    for m in a.map:
        if "=" not in m:
            ap.error(f"--map entry {m!r} is not CHAIN=MOLECULE")
        ch, mol = m.split("=", 1)
        if mol not in ref.by_name:
            ap.error(f"--map names {mol!r}, which the reference does not have "
                     f"(it has {sorted(ref.by_name)})")
        pairs.append((ch, mol))

    os.makedirs(os.path.join(a.out_dir, "toppar"), exist_ok=True)
    pdb = G.read_pdb(a.target_pdb, [c for c, _ in pairs])
    absent = [c for c, _ in pairs if c not in pdb]
    if absent:
        ap.error(f"{a.target_pdb} has no chain(s) {absent}")

    gsrc = G.GeometrySource(ref.molecules, frame, offsets)
    self_test(ref, patterns, log)

    log("\n== topology transfer ==")
    builds: List[ChainBuild] = []
    warnings: List[str] = []
    for ch, mol_name in pairs:
        tgt, notes = charmm_residues(pdb[ch], ref)
        if notes:
            log(f"  [{ch}] residue names mapped: " + ", ".join(notes))
        tb = T.TargetBuilder(ref, mol_name, tgt, mol_name, log=log)
        mol = tb.run(patterns)
        probs = T.check_topology(mol)
        log(f"  [{ch}] {len(mol.atoms)} atoms ({tb.n_protein_atoms} protein + "
            f"{len(mol.atoms) - tb.n_protein_atoms} glycan), total charge "
            f"{sum(x.charge for x in mol.atoms):+.3f}")
        for p in probs:
            log(f"      PROBLEM: {p}")
        warnings.extend(tb.warnings)
        muts = tb.mutations()
        log(f"  [{ch}] {len(muts)} substitution(s) vs {mol_name}: "
            + ", ".join(f"{r}{rn}->{tn}" for r, rn, _, tn in muts[:10])
            + (" ..." if len(muts) > 10 else ""))
        builds.append(ChainBuild(chain=ch, mol_name=mol_name, builder=tb,
                                 mol=mol, xyz=np.zeros((len(mol.atoms), 3)),
                                 placed=np.zeros(len(mol.atoms), bool)))

    log("\n== protein coordinates ==")
    for cb in builds:
        place_protein(cb, pdb[cb.chain], ref, gsrc, log)

    asm = build_assembly(builds)
    log("\n== acceptor orientation and glycan packing ==")
    sites = prepare_sites(builds, asm, ref, gsrc, log)
    reports, history = pack_glycans(
        asm, sites, cos_cut=a.cos_cut, sweeps=a.mc_sweeps, steps=a.mc_steps,
        seed=a.mc_seed, local_radius=a.local_radius,
        reorient=not a.no_reorient, tolerance=a.clash_tolerance, log=log)

    log("\n== geometry validation ==")
    stats = validate_geometry(asm, builds, ref, gsrc,
                              tolerance=a.clash_tolerance, log=log)

    log("\n== output ==")
    mol_names = []
    for cb in builds:
        name = f"PRO{cb.chain}" if len(cb.chain) == 1 else cb.mol_name
        mol_names.append(name)
        cb.mol.name = name
        p = os.path.join(a.out_dir, "toppar", f"{name}.itp")
        T.write_itp(cb.mol, p, banner=[
            f"generated by glycotransfer {__version__}",
            f"parameterisation transferred from {cb.builder.ref_mol_name}",
            f"target chain {cb.chain} of {os.path.basename(a.target_pdb)}",
            f"sequence identity to the reference: "
            f"{100*cb.builder.identity:.2f}%"])
        with open(os.path.join(a.out_dir, "toppar",
                               f"{name}_posre.itp"), "w") as fh:
            fh.write("[ position_restraints ]\n")
            for s in cb.mol.sections:
                if s.name == "position_restraints":
                    for idx, tail in s.terms:
                        fh.write(f"{idx[0]:6d}  " + "  ".join(tail) + "\n")
        log(f"  wrote {p}")

    gro = os.path.join(a.out_dir, "target_glycosylated.gro")
    G.write_gro(asm.atoms, asm.xyz, gro,
                title=a.system_name or f"glycotransfer {__version__}",
                box=frame.box)
    pdbout = os.path.join(a.out_dir, "target_glycosylated.pdb")
    G.write_pdb(asm.atoms, asm.xyz, pdbout, asm.chain_of,
                title=a.system_name or "glycotransfer")
    top = os.path.join(a.out_dir, "topol.top")
    write_top(top, mol_names, a.ff_include,
              a.system_name or "glycosylated homologue from glycotransfer")
    for p in write_mdp(a.out_dir):
        log(f"  wrote {p}")
    log(f"  wrote {gro}\n  wrote {pdbout}\n  wrote {top}")

    log("\n== sites ==")
    log(f"{'chain':>5s} {'residue':>9s} {'atom':>4s} {'glycan':>12s} "
        f"{'cos(outward)':>17s} {'clashing pairs':>17s} "
        f"{'closest contact':>17s} {'moved':>6s}")
    for r in reports:
        log(f"{r.chain:>5s} {r.residue:>9s} {r.attach:>4s} "
            f"{r.composition:>12s} "
            f"{r.cos_before:+7.2f} -> {r.cos_after:+6.2f} "
            f"{r.n_clash_before:8d} -> {r.n_clash_after:5d} "
            f"{r.min_contact_before*10:7.2f} -> {r.min_contact*10:6.2f} A "
            f"{'yes' if r.moved else 'no':>6s}")
    log("\nglycans transferred, by structure: " + ", ".join(
        f"{k} x{v}" for k, v in
        collections.Counter(r.composition for r in reports).most_common()))

    lost = [s for cb in builds for s in cb.builder.sites if s.tgt_res is None]
    if lost:
        log("\nsites not transferred:")
        for s in lost:
            log(f"  {s.ref_mol} {s.ref_resname}{s.ref_resnum}: {s.status}")
    if warnings:
        log("\nwarnings:")
        for w in sorted(set(warnings)):
            log(f"  {w}")
    unplaced = [u for cb in builds for u in cb.unplaced]
    if unplaced:
        log(f"\n{len(unplaced)} atom(s) could not be placed: {unplaced[:10]}")

    log(f"\ndone in {time.time()-t0:.0f} s")
    with open(os.path.join(a.out_dir, "glycotransfer.log"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
