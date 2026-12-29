#!/usr/bin/env python3
"""
disulfides -- find disulfide bridges by geometry and, on request, add them.

Part of Mec_Property.  Companion to glycotransfer and swap_homolog.

A CHARMM-GUI topology records cysteines as the builder left them.  If the
reference was built with every cysteine free, every structure derived from it
inherits free cysteines, even where two SG atoms sit at bonding distance.
This tool reports that, and will patch it.

    disulfides --top toppar/PRO?.itp --coords target_glycosylated.gro
    disulfides --top toppar/PRO?.itp --coords target_glycosylated.gro \
               --apply --template-top reference_with_cystines.itp \
               --out-dir patched/

Reporting is the default, because adding a bridge changes the chemistry: the
point of a transfer is usually to preserve the reference's characteristics,
not to improve on them.  Nothing is written without --apply.

Adding a bridge is not just an SG-SG bond.  In CHARMM the disulfide patch
also removes both HG1 atoms and retypes and recharges the CB, HB and SG
atoms.  Those replacement types and charges are copied from a cystine in a
topology that already has one -- the same principle glycotransfer uses, that
residue variants follow a reference rather than being invented here.  With no
such template available the run stops instead of guessing.  Angles, 1-4 pairs
and proper dihedrals are then rebuilt from the bond graph and diffed against
the originals, so the report says exactly what changed.
"""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

try:
    from scipy.spatial import cKDTree
except ImportError:  # pragma: no cover
    sys.exit("disulfides needs scipy (pip install scipy).")

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import gt_topology as T   # noqa: E402
from swap_homolog import load_structure   # noqa: E402

__version__ = "1.3.0"

#: Atom names the CHARMM disulfide patch removes from each cysteine.
THIOL_H = ("HG1", "HG", "HSG")


def bonds_of(mol) -> List[Tuple[int, int]]:
    for sec in mol.sections:
        if sec.name == "bonds":
            return [tuple(t[0]) for t in sec.terms]
    return []


def adjacency(bonds, atoms) -> Dict[int, Set[int]]:
    adj: Dict[int, Set[int]] = {a.nr: set() for a in atoms}
    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)
    return adj


def modal_tail(mol, name: str, default: List[str]) -> List[str]:
    """The trailing fields most sections use, so new terms match the file."""
    for sec in mol.sections:
        if sec.name == name and sec.terms:
            c = Counter(tuple(t[1]) for t in sec.terms)
            return list(c.most_common(1)[0][0])
    return default


def section(mol, name: str, guard=None):
    for sec in mol.sections:
        if sec.name == name and sec.guard == guard:
            return sec
    return None


def cystine_template(mols) -> Optional[Dict[str, Tuple[str, float]]]:
    """Types and charges of a disulfide-bonded cysteine, from any molecule."""
    for m in mols:
        m.index()
        sg = {a.nr for a in m.atoms if a.aname == "SG"}
        ss = [b for b in bonds_of(m) if b[0] in sg and b[1] in sg]
        if not ss:
            continue
        nr = ss[0][0]
        ri = m.res_of_atom[nr]
        return {m.by_nr[n].aname: (m.by_nr[n].typ, m.by_nr[n].charge)
                for n in m.res_atoms[ri]}
    return None


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(
        prog="disulfides",
        description="Find disulfide bridges by geometry; add them only when "
                    "asked.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--top", nargs="+", required=True, metavar="ITP",
                   help="topology file(s), in the order the coordinates run")
    p.add_argument("--coords", required=True,
                   help=".gro or .pdb matching those topologies")
    p.add_argument("--cutoff", type=float, default=0.25,
                   help="SG-SG distance in nm counted as a bridge")
    p.add_argument("--apply", action="store_true",
                   help="write patched topologies; without it nothing is "
                        "written and the run only reports")
    p.add_argument("--template-top", nargs="*", default=[], metavar="ITP",
                   help="topology holding a cystine to copy types and "
                        "charges from; defaults to --top itself")
    p.add_argument("--out-dir", default="disulfides_out")
    p.add_argument("--version", action="version",
                   version="disulfides %s" % __version__)
    args = p.parse_args(argv)

    mols: List = []
    for f in args.top:
        mols.extend(T.parse_itp(f))
    for m in mols:
        m.index()
    n_top = sum(len(m.atoms) for m in mols)

    frame = load_structure(args.coords)
    if n_top > len(frame.xyz):
        sys.exit("Topologies cover %d atoms, coordinates hold %d."
                 % (n_top, len(frame.xyz)))
    print("%d molecule(s), %d atoms; coordinates %s"
          % (len(mols), n_top, args.coords))

    # ---- detect ---------------------------------------------------------
    found: List[Tuple[int, int, int, float]] = []    # mol, nr_i, nr_j, dist
    already = 0
    offset = 0
    for mi, m in enumerate(mols):
        sg = [a for a in m.atoms if a.aname == "SG"]
        if not sg:
            offset += len(m.atoms)
            continue
        existing = {tuple(sorted(b)) for b in bonds_of(m)}
        sgset = {a.nr for a in sg}
        already += sum(1 for b in existing if b[0] in sgset and b[1] in sgset)
        pos = np.array([frame.xyz[offset + a.nr - 1] for a in sg])
        tree = cKDTree(pos)
        for i, j in tree.query_pairs(args.cutoff):
            a, b = sg[i].nr, sg[j].nr
            if tuple(sorted((a, b))) in existing:
                continue
            found.append((mi, a, b, float(np.linalg.norm(pos[i] - pos[j]))))
        offset += len(m.atoms)

    print("  disulfides already in the topology: %d" % already)
    print("  SG-SG pairs within %.2f nm and not bonded: %d"
          % (args.cutoff, len(found)))
    for mi, a, b, d in found:
        m = mols[mi]
        ri, rj = m.res_of_atom[a], m.res_of_atom[b]
        print("    %-6s %s%-5d - %s%-5d  %.3f nm"
              % (m.name, m.residues[ri][1], m.residues[ri][0],
                 m.residues[rj][1], m.residues[rj][0], d))

    if not found:
        print("\nNothing to add.")
        return 0
    if not args.apply:
        print("\nReporting only. Re-run with --apply to add these bridges "
              "(and --template-top\nif these topologies hold no cystine to "
              "copy types and charges from).")
        return 0

    # ---- template -------------------------------------------------------
    tmpl = cystine_template(mols)
    where = "the topologies themselves"
    if tmpl is None and args.template_top:
        tm: List = []
        for f in args.template_top:
            tm.extend(T.parse_itp(f))
        tmpl = cystine_template(tm)
        where = ", ".join(os.path.basename(f) for f in args.template_top)
    if tmpl is None:
        sys.exit("No cystine template available: neither these topologies nor "
                 "--template-top\ncontain a disulfide-bonded cysteine to copy "
                 "types and charges from. Supply one\nbuilt with the same "
                 "force field; this tool will not invent parameters.")
    print("\n  cystine template from %s: %d atoms, %s"
          % (where, len(tmpl),
             "no thiol hydrogen" if not any(h in tmpl for h in THIOL_H)
             else "WARNING: template still carries a thiol hydrogen"))

    os.makedirs(args.out_dir, exist_ok=True)
    by_mol: Dict[int, List[Tuple[int, int]]] = {}
    for mi, a, b, _d in found:
        by_mol.setdefault(mi, []).append((a, b))

    written = []
    for mi, m in enumerate(mols):
        pairs = by_mol.get(mi, [])
        out = os.path.join(args.out_dir, "%s.itp" % m.name)
        if not pairs:
            T.write_itp(m, out, banner=["unchanged by disulfides %s" % __version__])
            written.append((out, 0, 0, 0))
            continue

        # atoms to delete: the thiol hydrogen of every cysteine in a bridge
        doomed: Set[int] = set()
        touched: Set[int] = set()
        for a, b in pairs:
            for nr in (a, b):
                ri = m.res_of_atom[nr]
                touched.add(ri)
                for n in m.res_atoms[ri]:
                    if m.by_nr[n].aname in THIOL_H:
                        doomed.add(n)

        # retype and recharge the bridged cysteines from the template
        changed_q = 0.0
        for ri in touched:
            for n in m.res_atoms[ri]:
                at = m.by_nr[n]
                if at.nr in doomed:
                    changed_q -= at.charge
                    continue
                if at.aname in tmpl:
                    typ, q = tmpl[at.aname]
                    changed_q += q - at.charge
                    at.typ, at.charge = typ, q

        old_bonds = bonds_of(m)
        new_bonds = old_bonds + [tuple(sorted(p)) for p in pairs]
        new_bonds = [b for b in new_bonds
                     if b[0] not in doomed and b[1] not in doomed]

        adj = adjacency(new_bonds, [a for a in m.atoms if a.nr not in doomed])
        angles = T.derive_angles(adj)
        propers = T.derive_propers(new_bonds, adj)
        pairs14 = T.derive_pairs(propers, new_bonds, angles)

        def old_set(name):
            sec = section(m, name)
            return {tuple(t[0]) for t in sec.terms} if sec else set()

        d_ang = len(set(angles) - old_set("angles"))
        d_prp = len(set(propers) - old_set("dihedrals"))
        d_pr = len(set(pairs14) - old_set("pairs"))

        # rebuild the derived sections, keeping each file's own trailing fields
        for name, terms, default in (("bonds", new_bonds, ["1"]),
                                     ("angles", angles, ["5"]),
                                     ("pairs", pairs14, ["1"])):
            tail = modal_tail(m, name, default)
            sec = section(m, name)
            if sec is None:
                sec = T.Section(name=name)
                m.sections.append(sec)
            sec.terms = [(tuple(t), list(tail)) for t in terms]

        # proper dihedrals share [ dihedrals ] with impropers; keep impropers
        dsec = section(m, "dihedrals")
        impr = [t for t in dsec.terms if len(t[1]) and t[1][0] in ("2", "4")]
        ptail = modal_tail(m, "dihedrals", ["9"])
        if impr:
            c = Counter(tuple(t[1]) for t in dsec.terms
                        if t[1] and t[1][0] == "9")
            ptail = list(c.most_common(1)[0][0]) if c else ptail
        keep_impr = [t for t in impr
                     if not any(n in doomed for n in t[0])]
        dsec.terms = ([(tuple(t), list(ptail)) for t in propers] + keep_impr)

        # every other section: drop terms touching a deleted atom
        for sec in m.sections:
            if sec.name in ("bonds", "angles", "pairs", "dihedrals"):
                continue
            sec.terms = [t for t in sec.terms
                         if not any(n in doomed for n in t[0])]

        # renumber
        kept = [a for a in m.atoms if a.nr not in doomed]
        remap = {a.nr: i + 1 for i, a in enumerate(kept)}
        for i, a in enumerate(kept):
            a.nr = i + 1
            a.cgnr = i + 1
        m.atoms = kept
        for sec in m.sections:
            sec.terms = [(tuple(remap[n] for n in t[0]), t[1])
                         for t in sec.terms]
        m.index()

        q = sum(a.charge for a in m.atoms)
        T.write_itp(m, out, banner=[
            "patched by disulfides %s" % __version__,
            "%d disulfide bridge(s) added; %d thiol hydrogen(s) removed"
            % (len(pairs), len(doomed)),
            "cystine types and charges copied from %s" % where])
        written.append((out, len(pairs), len(doomed), q))
        print("  %-6s +%d bridge(s), -%d atom(s); new terms: %d angles, "
              "%d pairs, %d dihedrals; qtot %+.3f"
              % (m.name, len(pairs), len(doomed), d_ang, d_pr, d_prp, q))

    print("\n--- written ---")
    for out, nb, nd, q in written:
        print("  %s" % out)
    print("\nAtom counts changed, so the coordinate file must lose the same "
          "thiol hydrogens.\nRe-run glycotransfer with a reference that "
          "carries the bridges, or strip those atoms\nfrom the .gro in the "
          "same order before grompp.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
