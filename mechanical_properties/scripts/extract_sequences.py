#!/usr/bin/env python3
"""Write the protein sequence of each variant to FASTA, straight from the topology.

The sequence is read from the simulated system itself, not from the model that
was meant to be built, so it says what was actually simulated.

Usage
-----
    python3 extract_sequences.py \
        --inputs wt=wt/wt_rep1_analysis/spike_ref.tpr \
                 delta=delta/delta_rep1_analysis/spike_ref.tpr \
                 omicron=omicron/omicron_rep1_analysis/spike_ref.tpr \
        --output sequences.fasta

With --reference, each sequence is also compared with that one: the residue
numbers missing from the variant, those inserted, and every substitution are
listed in reference numbering.
"""

import argparse
import os
import sys

import MDAnalysis as mda

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from _seqmap import seq_from_residues, align
except ImportError:
    sys.exit("Error: _seqmap.py must sit next to this script, or in the "
             "mechanical_properties scripts directory on sys.path.")

PEPTIDE_BOND_MAX = 2.0


def chains_of(path):
    """-> list of residue groups, one per chain, split on chain breaks."""
    u = mda.Universe(path)
    prot = u.select_atoms("protein")
    residues = prot.residues
    n = len(residues)
    if n == 0:
        sys.exit(f"Error: no protein residues in {path}")

    try:
        prot.positions
        has_coords = True
    except Exception:
        has_coords = False

    resindices = [r.resindex for r in residues]
    try:
        segids = [str(r.segid) for r in residues]
    except Exception:
        segids = [""] * n

    breaks = []
    for i in range(n - 1):
        if segids[i] != segids[i + 1] or resindices[i + 1] != resindices[i] + 1:
            breaks.append(i)
            continue
        if has_coords:
            import numpy as np
            c = residues[i].atoms.select_atoms("name C")
            nn = residues[i + 1].atoms.select_atoms("name N")
            if len(c) and len(nn) and \
               np.linalg.norm(c.positions[0] - nn.positions[0]) > PEPTIDE_BOND_MAX:
                breaks.append(i)

    starts = [0] + [i + 1 for i in breaks]
    ends = [i + 1 for i in breaks] + [n]
    return [residues[a:b] for a, b in zip(starts, ends)]


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def compare(ref_seq, var_seq, ref_name, var_name):
    pairs = align(ref_seq, var_seq)
    matched_ref = {i for i, _ in pairs}
    matched_var = {j for _, j in pairs}
    missing = [i + 1 for i in range(len(ref_seq)) if i not in matched_ref]
    inserted = [j + 1 for j in range(len(var_seq)) if j not in matched_var]
    subs = [(i + 1, ref_seq[i], j + 1, var_seq[j])
            for i, j in pairs if ref_seq[i] != var_seq[j]]

    print(f"\n--- {var_name} against {ref_name} ---")
    print(f"  length {len(ref_seq)} -> {len(var_seq)}")
    print(f"  deleted ({len(missing)}), in {ref_name} numbering: "
          f"{_runs(missing) if missing else 'none'}")
    print(f"  inserted ({len(inserted)}), at positions of {var_name}: "
          f"{_runs(inserted) if inserted else 'none'}")
    print(f"  substitutions ({len(subs)}): "
          + (", ".join(f"{a}{ri}{b}" for ri, a, _, b in subs) if subs else "none"))
    return missing, inserted, subs


def _runs(nums):
    """[69,70,143,144,145] -> '69-70, 143-145'"""
    out, start, prev = [], None, None
    for x in nums:
        if start is None:
            start = prev = x
        elif x == prev + 1:
            prev = x
        else:
            out.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = prev = x
    if start is not None:
        out.append(f"{start}-{prev}" if start != prev else f"{start}")
    return ", ".join(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", nargs="+", required=True,
                   help="name=path pairs, e.g. wt=wt/rep1/spike_ref.tpr")
    p.add_argument("--output", default="sequences.fasta")
    p.add_argument("--reference", default=None,
                   help="Name of the entry to compare the others with (e.g. wt)")
    p.add_argument("--all_chains", action="store_true",
                   help="Write every chain. Default: the first chain only, "
                        "since the protomers of a homotrimer are copies.")
    args = p.parse_args()

    entries = {}
    for item in args.inputs:
        if "=" not in item:
            sys.exit(f"Error: '{item}' must be name=path")
        name, path = item.split("=", 1)
        entries[name] = path

    records, first_seq = [], {}
    for name, path in entries.items():
        chains = chains_of(path)
        print(f"{name:10s} {len(chains)} chain(s): "
              f"{', '.join(str(len(c)) for c in chains)} residues  [{path}]")
        for k, ch in enumerate(chains):
            seq = seq_from_residues(ch)
            label = chr(ord("A") + k)
            if k == 0:
                first_seq[name] = seq
            if args.all_chains or k == 0:
                records.append((f"{name}_chain{label}", seq))
        same = {seq_from_residues(c) for c in chains}
        if len(same) > 1:
            print(f"           note: the chains of {name} are not identical "
                  f"({len(same)} distinct sequences)")

    with open(args.output, "w") as fh:
        for header, seq in records:
            fh.write(f">{header} length={len(seq)}\n{wrap(seq)}\n")
    print(f"\nwritten: {args.output}  ({len(records)} records)")

    names = list(first_seq)
    print("\npairwise: are the sequences identical?")
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            print(f"  {a} vs {b}: {first_seq[a] == first_seq[b]}")

    if args.reference:
        if args.reference not in first_seq:
            sys.exit(f"Error: --reference {args.reference} is not among the inputs")
        ref = first_seq[args.reference]
        for name, seq in first_seq.items():
            if name == args.reference:
                continue
            compare(ref, seq, args.reference, name)


if __name__ == "__main__":
    main()
