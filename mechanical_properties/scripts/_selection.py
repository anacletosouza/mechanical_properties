"""One backbone site per residue, for all-atom and for coarse-grained models.

An all-atom protein marks a residue by its alpha carbon (`CA`); a Martini coarse-grained protein
marks it by its backbone bead (`BB`). Every analysis of this package needs one such site per
residue, and nothing else about it changes between the two models, so the atom name is resolved
once from the structure instead of being written into each script.

`protein` in MDAnalysis matches by residue name, so it holds for a Martini protein as well; where
it selects nothing (non-standard residue names) the bare atom name is used.
"""

BACKBONE_NAMES = ("CA", "BB")        # all-atom, coarse-grained (Martini)


def backbone_name(u, user=None):
    """Atom name of the backbone site: 'CA' (all-atom), 'BB' (Martini), or `user` as given."""
    if user:
        return user
    for n in BACKBONE_NAMES:
        if len(u.select_atoms(f"name {n}")) > 0:
            return n
    raise SystemExit(
        "no backbone site found: this structure has no atom named CA (all-atom) and none named BB "
        "(Martini coarse-grained). Give the name of yours with --backbone_name.")


def backbone_selection(u, user=None):
    """'name CA' or 'name BB', from the structure."""
    return f"name {backbone_name(u, user)}"


def protein_backbone_selection(u, user=None):
    """'protein and name CA|BB', or the bare name where 'protein' matches nothing."""
    n = backbone_name(u, user)
    s = f"protein and name {n}"
    return s if len(u.select_atoms(s)) > 0 else f"name {n}"


def add_backbone_argument(parser):
    parser.add_argument("--backbone_name", default=None,
                        help="atom name of the backbone site, one per residue (default: CA if the "
                             "structure has it, else BB for a Martini coarse-grained model)")
