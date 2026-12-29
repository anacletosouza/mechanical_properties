#!/usr/bin/env python3
"""Per-domain RMSD for structural integrity.

The question this module answers is whether each structural domain keeps its
fold over the trajectory, separately from how the domains move with respect to
one another.  Two measures are produced:

  internal   each domain is superposed on its OWN reference conformation before
             the RMSD is taken.  Rigid-body motion of the domain is removed, so
             the value reports internal deformation only.  This is the measure
             of structural integrity.

  displaced  every frame is superposed on a common anchor region (the
             transmembrane segment by default) and the domain RMSD is then
             computed WITHOUT further superposition.  The value mixes internal
             deformation with the displacement of the domain relative to the
             anchor, and reports how far the domain travels.

Each protomer is treated separately, so a trimer gives three values per domain
per frame; the mean over protomers and the dispersion between them are both
reported.

Example
-------
mec-property rmsd-domains \
    --tpr_files wt_rep1/spike_ref.tpr wt_rep2/spike_ref.tpr \
    --xtc_files wt_rep1/md_center_fit.xtc wt_rep2/md_center_fit.xtc \
    --labels rep1 rep2 \
    --domains spike \
    --chain_lengths A:1273,B:1273,C:1273 \
    --output rmsd_domains_wt
"""

import argparse
import sys
import os
from pathlib import Path

import numpy as np
import pandas as pd
import MDAnalysis as mda
from MDAnalysis.analysis import rms, align

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _seqmap import seq_from_residues, map_domains
try:
    from _plain_axes import series_style
except Exception:                                    # pragma: no cover
    def series_style(i):
        cyc = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
               "#E69F00", "#56B4E9", "#F0E442", "#000000"]
        sty = ["-", "--", "-.", ":"]
        return cyc[i % len(cyc)], sty[i % len(sty)]

RMSD_BIN_A = 0.1

# ----------------------------------------------------------------------------
# Domain presets.  Residue numbers are LOCAL to one protomer (1-1273).
#
# "spike" follows the domain boundaries quoted in the Results of the
# manuscript; "spike_fig1" follows those given in the caption of Figure 1A.
# The two sets differ, and the choice must be stated in the Methods.
# ----------------------------------------------------------------------------
PRESETS = {
    "spike": {
        "NTD":   (14, 305),
        "RBD":   (319, 541),
        "RBM":   (438, 506),
        "SD1/2": (542, 685),
        "FP":    (816, 835),
        "HR1":   (912, 984),
        "CH":    (985, 1034),
        "CD":    (1076, 1141),
        "HR2":   (1163, 1213),
        "TM":    (1213, 1237),
        "CT":    (1237, 1273),
    },
    "spike_fig1": {
        "NTD": (14, 273),
        "RBD": (332, 531),
        "SD1": (532, 590),
        "SD2": (591, 677),
        "FP":  (816, 832),
        "HR1": (897, 985),
        "HR2": (1076, 1213),
        "TM":  (1214, 1254),
    },
}

DEFAULT_ANCHOR = "TM"


# ----------------------------------------------------------------------------
# parsing helpers
# ----------------------------------------------------------------------------
def _parse_domain_list(spec):
    out = {}
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "=" not in part or ":" not in part:
            sys.exit(f"Error: cannot parse domain '{part}'. "
                     f"Use NAME=start:end, or one of {sorted(PRESETS)}.")
        name, rng = part.split("=", 1)
        a, b = rng.split(":", 1)
        out[name.strip()] = (int(a), int(b))
    return out


def parse_domains(spec):
    """Parse the --domains argument.

    Two forms are accepted.  The same domains for every chain:

        spike
        NTD=14:305,RBD=319:541

    or one block per chain, separated by ';', for a complex whose chains are
    not copies of one another:

        A:NTD=14:305,RBD=319:541;B:LINKER=1:40;C:CTD=1:120

    Returns (domains, per_chain) where per_chain is True for the second form;
    in that case domains is {chain: {name: (start, end)}}.
    """
    spec = spec.strip()
    if spec in PRESETS:
        return dict(PRESETS[spec]), False

    blocks = [b for b in spec.split(";") if b.strip()]
    looks_per_chain = any(
        ":" in b.split(",", 1)[0] and "=" in b and
        b.split(":", 1)[0].strip().count("=") == 0 and
        "=" not in b.split(":", 1)[0]
        for b in blocks)

    if len(blocks) > 1 or looks_per_chain:
        out = {}
        for b in blocks:
            if ":" not in b:
                sys.exit(f"Error: per-chain block '{b}' needs the form CHAIN:NAME=a:b")
            chain, rest = b.split(":", 1)
            out[chain.strip()] = _parse_domain_list(rest)
        return out, True

    return _parse_domain_list(spec), False


def parse_chain_lengths(spec):
    """'A:1273,B:1273,C:1273' (optionally prefixed 'fix=') -> {chain: length}"""
    if not spec:
        return None
    if spec.startswith("fix="):
        spec = spec[4:]
    out = {}
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        chain, length = part.split(":", 1)
        out[chain.strip()] = int(length)
    return out


PEPTIDE_BOND_MAX = 2.0      # Angstrom; a real C-N bond is about 1.33


def detect_chains(universe, labels=None):
    """Split the protein into chains without assuming they are equal in length.

    A chain break is placed wherever consecutive protein residues are not
    joined by a peptide bond, judged on the distance between the C of one
    residue and the N of the next.  Residue-index gaps and segid changes are
    honoured as breaks too.  This is what makes a complex of unequal chains, or
    a heteromer, come out right; splitting the protein into equal blocks would
    silently mis-assign every residue after the first chain.
    """
    prot = universe.select_atoms("protein")
    residues = prot.residues
    n = len(residues)
    if n == 0:
        sys.exit("Error: no protein residues found.")

    resindices = np.array([r.resindex for r in residues])
    try:
        segids = np.array([str(r.segid) for r in residues])
    except Exception:
        segids = np.array([""] * n)

    # A topology loaded on its own (a .tpr with no structure file) carries no
    # coordinates, so the bond test is simply skipped there.
    try:
        prot.positions
        has_coords = True
    except Exception:
        has_coords = False

    breaks = set()
    for i in range(n - 1):
        if segids[i] != segids[i + 1]:
            breaks.add(i)
            continue
        if resindices[i + 1] != resindices[i] + 1:
            breaks.add(i)
            continue
        if not has_coords:
            continue
        c = residues[i].atoms.select_atoms("name C")
        nn = residues[i + 1].atoms.select_atoms("name N")
        if len(c) == 0 or len(nn) == 0:
            continue                      # cannot judge; assume continuous
        if np.linalg.norm(c.positions[0] - nn.positions[0]) > PEPTIDE_BOND_MAX:
            breaks.add(i)

    if not has_coords and len(breaks) == 0:
        print("  NOTE: this topology has no coordinates and shows neither segid "
              "changes nor gaps in residue numbering, so chain breaks cannot be "
              "found. Pass --chain_lengths, or give a structure file that has "
              "coordinates.")

    starts = [0] + [i + 1 for i in sorted(breaks)]
    ends = [i + 1 for i in sorted(breaks)] + [n]
    blocks = {}
    for k, (a, b) in enumerate(zip(starts, ends)):
        label = labels[k] if labels and k < len(labels) else chr(ord("A") + k)
        blocks[label] = np.arange(a, b)
    return blocks


def resolve_chains(universe, chain_lengths, n_chains):
    """Return {chain_label: array of residue indices into the protein residues}.

    Residues of the protein are taken in topology order.  Lengths given on the
    command line are used as they stand and are never second-guessed; without
    them the chains are detected from the topology.
    """
    prot = universe.select_atoms("protein")
    n_res = len(prot.residues)

    if chain_lengths:
        total = sum(chain_lengths.values())
        if total != n_res:
            print(f"  WARNING: the chain lengths given sum to {total} residues "
                  f"but the topology has {n_res} protein residues.")
        blocks, start = {}, 0
        for chain, length in chain_lengths.items():
            if start >= n_res:
                print(f"  WARNING: chain {chain} starts past the last residue.")
                break
            blocks[chain] = np.arange(start, min(start + length, n_res))
            start += length
        if start < n_res:
            print(f"  WARNING: {n_res - start} protein residues after the last "
                  f"chain given are not assigned to any chain.")
        return blocks

    blocks = detect_chains(universe)
    if n_chains and len(blocks) != n_chains:
        if len(blocks) == 1 and n_res % n_chains == 0:
            sys.exit(
                f"Error: the chains could not be told apart in this topology "
                f"(one block of {n_res} residues) but --n_chains says {n_chains}. "
                f"Splitting into equal blocks would be a guess and would be "
                f"silently wrong for chains of unequal length, so it is not done. "
                f"Pass --chain_lengths explicitly, e.g. "
                f"--chain_lengths \"A:{n_res // n_chains},B:{n_res // n_chains},"
                f"C:{n_res // n_chains}\".")
        print(f"  WARNING: {len(blocks)} chains detected but --n_chains says "
              f"{n_chains}. Going with what the topology shows; pass "
              f"--chain_lengths to decide it yourself.")
    return blocks


def domains_for_chains(domains, per_chain, chain_blocks):
    """-> {chain: {name: (first, last)}} for every detected chain."""
    if not per_chain:
        return {c: dict(domains) for c in chain_blocks}
    out = {}
    for c in chain_blocks:
        if c in domains:
            out[c] = dict(domains[c])
        else:
            print(f"  WARNING: no domains given for chain {c}; it is skipped.")
            out[c] = {}
    for c in domains:
        if c not in chain_blocks:
            print(f"  WARNING: domains given for chain {c}, which was not found.")
    return out


def build_groups(universe, chain_blocks, dom_by_chain, atom_sel):
    """{(chain, domain): AtomGroup} using residue positions local to each chain."""
    prot = universe.select_atoms("protein")
    residues = prot.residues
    groups = {}
    for chain, idx in chain_blocks.items():
        for dom, (first, last) in dom_by_chain.get(chain, {}).items():
            # local residue number i (1-based) -> residue idx[i-1]
            lo, hi = first - 1, last           # half-open on the local index
            lo = max(lo, 0)
            hi = min(hi, len(idx))
            if hi <= lo:
                print(f"  WARNING: {chain}/{dom} is empty for this topology.")
                continue
            sel = residues[idx[lo:hi]].atoms.select_atoms(atom_sel)
            if len(sel) == 0:
                print(f"  WARNING: {chain}/{dom} selected no '{atom_sel}' atoms.")
                continue
            groups[(chain, dom)] = sel
    return groups


# ----------------------------------------------------------------------------
# core
# ----------------------------------------------------------------------------
def analyse_replica(tpr, xtc, domains, per_chain, chain_lengths, n_chains,
                    atom_sel, anchor, start_time_ps, modes, stride,
                    ref_seqs=None):
    """Return (times_ps, {(chain, domain, mode): rmsd array})."""
    u = mda.Universe(tpr, xtc)
    print(f"  loaded {len(u.trajectory)} frames, {len(u.atoms)} atoms")

    chain_blocks = resolve_chains(u, chain_lengths, n_chains)
    print(f"  chains: {', '.join(f'{k} ({len(v)} res)' for k, v in chain_blocks.items())}")

    dom_by_chain = domains_for_chains(domains, per_chain, chain_blocks)

    # Variants carry indels, so a residue number of the reference sequence is
    # not the same position inside a chain. Map the boundaries by alignment,
    # each chain against the reference chain in the same position.
    if ref_seqs:
        prot = u.select_atoms("protein").residues
        for k, (chain, idx) in enumerate(chain_blocks.items()):
            if k >= len(ref_seqs):
                print(f"  WARNING: no reference chain for {chain}; "
                      f"its domains are used as given.")
                continue
            var_seq = seq_from_residues(prot[idx])
            if var_seq == ref_seqs[k]:
                print(f"  chain {chain}: sequence identical to the reference")
                continue
            print(f"  chain {chain}: sequence differs from the reference "
                  f"({len(ref_seqs[k])} -> {len(var_seq)} residues); mapping domains")
            dom_by_chain[chain] = map_domains(dom_by_chain[chain],
                                              ref_seqs[k], var_seq)
            print("    " + ", ".join(f"{a} {b[0]}-{b[1]}"
                                     for a, b in dom_by_chain[chain].items()))

    groups = build_groups(u, chain_blocks, dom_by_chain, atom_sel)
    if not groups:
        sys.exit("Error: no domain selections could be built.")

    anchor_groups = {}
    if "displaced" in modes:
        for chain in chain_blocks:
            key = (chain, anchor)
            if key in groups:
                anchor_groups[chain] = groups[key]
        if not anchor_groups:
            print(f"  WARNING: anchor domain '{anchor}' not found; "
                  f"'displaced' mode disabled.")
            modes = [m for m in modes if m != "displaced"]

    # reference = first frame at or after start_time_ps
    ref_coords, ref_anchor = {}, {}
    ref_found = False
    for ts in u.trajectory:
        if start_time_ps is None or ts.time >= start_time_ps:
            for key, g in groups.items():
                ref_coords[key] = g.positions.copy()
            for chain, g in anchor_groups.items():
                ref_anchor[chain] = g.positions.copy()
            print(f"  reference frame: t = {ts.time/1000:.1f} ns")
            ref_found = True
            break
    if not ref_found:
        sys.exit("Error: no frame at or after --start_time_ps.")

    times = []
    series = {(c, d, m): [] for (c, d) in groups for m in modes}

    for i, ts in enumerate(u.trajectory):
        if start_time_ps is not None and ts.time < start_time_ps:
            continue
        if stride > 1 and (i % stride):
            continue
        times.append(ts.time)

        if "displaced" in modes:
            # one superposition per protomer, on the anchor region
            fitted = {}
            for chain, g in anchor_groups.items():
                mob = g.positions - g.positions.mean(axis=0)
                ref = ref_anchor[chain] - ref_anchor[chain].mean(axis=0)
                R, _ = align.rotation_matrix(mob, ref)
                fitted[chain] = (R, g.positions.mean(axis=0),
                                 ref_anchor[chain].mean(axis=0))

        for (chain, dom), g in groups.items():
            pos = g.positions
            if "internal" in modes:
                series[(chain, dom, "internal")].append(
                    float(rms.rmsd(pos, ref_coords[(chain, dom)],
                                   superposition=True)))
            if "displaced" in modes and chain in fitted:
                R, com_mob, com_ref = fitted[chain]
                moved = (pos - com_mob) @ R.T + com_ref
                diff = moved - ref_coords[(chain, dom)]
                series[(chain, dom, "displaced")].append(
                    float(np.sqrt((diff ** 2).sum() / len(diff))))

    return np.array(times), {k: np.array(v) for k, v in series.items() if len(v)}


# ----------------------------------------------------------------------------
# outputs
# ----------------------------------------------------------------------------
def write_outputs(results, domains, modes, outdir):
    tsv = outdir / "TSV"
    figs = outdir / "FIGURES"
    tsv.mkdir(parents=True, exist_ok=True)
    figs.mkdir(parents=True, exist_ok=True)

    per_replica_rows = []
    summary_rows = []

    for mode in modes:
        # ---------------- time series, one file per replica ----------------
        for label, (times, series) in results.items():
            data = {"Time_ns": times / 1000.0}
            doms = [d for d in domains if any(k[1] == d and k[2] == mode
                                              for k in series)]
            for dom in doms:
                cols = [series[k] for k in series if k[1] == dom and k[2] == mode]
                stack = np.vstack(cols)
                for k in sorted([k for k in series if k[1] == dom and k[2] == mode]):
                    data[f"{dom}_{k[0]}"] = series[k]
                data[f"{dom}_mean"] = stack.mean(axis=0)
            pd.DataFrame(data).to_csv(
                tsv / f"rmsd_{mode}_{label}.tsv", sep="\t",
                index=False, float_format="%.3f")

            for dom in doms:
                stack = np.vstack([series[k] for k in series
                                   if k[1] == dom and k[2] == mode])
                protomer_means = stack.mean(axis=1)
                per_replica_rows.append({
                    "Mode": mode, "Replica": label, "Domain": dom,
                    "Mean_A": stack.mean(),
                    "SD_time_A": stack.mean(axis=0).std(ddof=0),
                    "SD_protomer_A": protomer_means.std(ddof=1) if len(protomer_means) > 1 else np.nan,
                    "Max_A": stack.max(),
                    "Frames": stack.shape[1],
                })

        # ---------------- across-replica summary ----------------
        df_rep = pd.DataFrame([r for r in per_replica_rows if r["Mode"] == mode])
        for dom in domains:
            sub = df_rep[df_rep["Domain"] == dom]
            if sub.empty:
                continue
            summary_rows.append({
                "Mode": mode, "Domain": dom,
                "Mean_A": sub["Mean_A"].mean(),
                "SD_between_replicas_A": sub["Mean_A"].std(ddof=1) if len(sub) > 1 else np.nan,
                "Max_A": sub["Max_A"].max(),
                "N_replicas": len(sub),
            })

    df_rep = pd.DataFrame(per_replica_rows)
    df_rep.to_csv(tsv / "rmsd_per_replica.tsv", sep="\t",
                  index=False, float_format="%.3f")
    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(tsv / "rmsd_summary.tsv", sep="\t",
                  index=False, float_format="%.3f")

    # ---------------- figures ----------------
    for mode in modes:
        doms = [d for d in domains
                if any(k[1] == d and k[2] == mode
                       for _, s in results.values() for k in s)]
        if not doms:
            continue
        ncol = min(3, len(doms))
        nrow = (len(doms) + ncol - 1) // ncol
        fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.0 * nrow),
                                 squeeze=False)
        axes = axes.flatten()
        for ax, dom in zip(axes, doms):
            for i, (label, (times, series)) in enumerate(results.items()):
                keys = [k for k in series if k[1] == dom and k[2] == mode]
                if not keys:
                    continue
                m = np.vstack([series[k] for k in keys]).mean(axis=0)
                c, ls = series_style(i)
                ax.plot(times / 1000.0, m, color=c, ls=ls, lw=1.2, label=label)
            ax.set_title(dom, fontsize=11, fontweight="bold")
            ax.set_xlabel("Time (ns)", fontsize=9)
            ax.set_ylabel("RMSD (Å)", fontsize=9)
            ax.tick_params(labelsize=8)
        for ax in axes[len(doms):]:
            ax.set_visible(False)
        axes[0].legend(fontsize=8, frameon=False)
        fig.suptitle(f"Per-domain RMSD ({mode})", fontsize=12, fontweight="bold")
        fig.tight_layout()
        for ext in ("png", "svg"):
            fig.savefig(figs / f"rmsd_domains_{mode}.{ext}",
                        dpi=300, bbox_inches="tight")
        plt.close(fig)

    return df_rep, df_sum


def main():
    p = argparse.ArgumentParser(
        description="Per-domain RMSD (structural integrity) for MD trajectories.")
    p.add_argument("--tpr_files", nargs="+", required=True)
    p.add_argument("--xtc_files", nargs="+", required=True)
    p.add_argument("--labels", nargs="+",
                   help="One label per replica (default rep1, rep2, ...)")
    p.add_argument("--domains", default="spike",
                   help="'spike', 'spike_fig1', 'NAME=start:end,...' applied to "
                        "every chain, or 'A:NAME=a:b,...;B:NAME=a:b,...' to give "
                        "each chain its own domains (for a complex whose chains "
                        "are not copies of one another)")
    p.add_argument("--chain_lengths", default=None,
                   help="A:1273,B:1273,C:1273. Omit to split the protein into "
                        "--n_chains equal blocks, which handles variants whose "
                        "chains are shorter because of deletions.")
    p.add_argument("--reference_tpr", default=None,
                   help="Topology of the reference variant (Wuhan-Hu-1). When "
                        "given, --domains is read in reference numbering and "
                        "mapped onto each system by sequence alignment, so that "
                        "indels in Delta and Omicron are accounted for.")
    p.add_argument("--n_chains", type=int, default=None,
                   help="How many chains you expect. Only a cross-check: the "
                        "chains are detected from the topology, and a mismatch "
                        "is reported rather than forced.")
    p.add_argument("--atom_selection", default="backbone",
                   help="MDAnalysis selection within each domain (default backbone)")
    p.add_argument("--mode", default="internal",
                   choices=["internal", "displaced", "both"])
    p.add_argument("--anchor", default=DEFAULT_ANCHOR,
                   help=f"Domain used as the common frame in 'displaced' mode "
                        f"(default {DEFAULT_ANCHOR})")
    p.add_argument("--start_time_ps", type=float, default=None)
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--backbone_name", default=None,
                   help="atom name of the backbone site, one per residue "
                   "(default: CA if the structure has it, else BB for a Martini "
                   "coarse-grained model)")
    p.add_argument("--output", default="rmsd_domains_results")
    args = p.parse_args()

    if len(args.tpr_files) != len(args.xtc_files):
        sys.exit("Error: --tpr_files and --xtc_files must have the same length.")
    labels = args.labels or [f"rep{i+1}" for i in range(len(args.tpr_files))]
    if len(labels) != len(args.tpr_files):
        sys.exit("Error: --labels must have one entry per replica.")

    domains, per_chain = parse_domains(args.domains)
    chain_lengths = parse_chain_lengths(args.chain_lengths)
    modes = ["internal", "displaced"] if args.mode == "both" else [args.mode]
    all_domain_names = (list(dict.fromkeys(
        n for d in domains.values() for n in d)) if per_chain else list(domains))

    outdir = Path(args.output).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    print("=" * 62)
    print("Per-domain RMSD")
    print("=" * 62)
    if per_chain:
        print("domains, per chain:")
        for c, d in domains.items():
            print(f"  {c}: " + ", ".join(f"{k} {v[0]}-{v[1]}" for k, v in d.items()))
    else:
        print(f"domains ({args.domains}): "
              f"{', '.join(f'{k} {v[0]}-{v[1]}' for k, v in domains.items())}")
    print(f"atom selection: {args.atom_selection}   mode(s): {', '.join(modes)}")

    ref_seqs = None
    if args.reference_tpr:
        ref_u = mda.Universe(args.reference_tpr)
        ref_blocks = resolve_chains(ref_u, chain_lengths, None)
        ref_prot = ref_u.select_atoms("protein").residues
        ref_seqs = [seq_from_residues(ref_prot[idx]) for idx in ref_blocks.values()]
        print(f"reference: {args.reference_tpr} -> "
              f"{len(ref_seqs)} chain(s) of "
              f"{', '.join(str(len(s)) for s in ref_seqs)} residues; "
              f"domain numbering is read against it")

    results = {}
    for label, tpr, xtc in zip(labels, args.tpr_files, args.xtc_files):
        print(f"\n--- {label} ---")
        results[label] = analyse_replica(
            tpr, xtc, domains, per_chain, chain_lengths, args.n_chains,
            args.atom_selection, args.anchor, args.start_time_ps,
            modes, args.stride, ref_seqs=ref_seqs)

    df_rep, df_sum = write_outputs(results, all_domain_names, modes, outdir)

    print("\n" + "=" * 62)
    print("Summary (mean over protomers, frames and replicas)")
    print("=" * 62)
    for mode in modes:
        sub = df_sum[df_sum["Mode"] == mode]
        print(f"\n[{mode}]")
        print(f"{'Domain':10s} {'Mean (Å)':>10s} {'SD reps (Å)':>12s} {'Max (Å)':>9s}")
        for _, r in sub.iterrows():
            sd = "n/a" if np.isnan(r['SD_between_replicas_A']) else f"{r['SD_between_replicas_A']:.2f}"
            print(f"{r['Domain']:10s} {r['Mean_A']:10.2f} {sd:>12s} {r['Max_A']:9.2f}")
    print(f"\nWritten to {outdir}")


if __name__ == "__main__":
    main()
