"""Map residue numbers of a reference sequence onto a variant that carries indels.

Variants of the SARS-CoV-2 Spike carry deletions and insertions, so the position
of a residue inside a protomer is not the same in every variant: in Delta the
deletion of 157-158 shifts everything downstream by two, and in Omicron BA.1 the
deletions of 69-70 and 143-145 together with the insertion after 214 shift it
again.  Domain boundaries quoted in reference (Wuhan-Hu-1) numbering therefore
cannot be applied to a variant as they stand.

This module aligns the two sequences and returns, for every reference residue
number, the 1-based position of the matching residue inside the variant chain.
A Needleman-Wunsch global alignment with affine gaps is implemented directly so
that the package gains no new dependency.
"""

import numpy as np

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # CHARMM / AMBER protonation variants
    "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K",
    "ACE": "X", "NME": "X", "NMA": "X",
}

MATCH, MISMATCH = 2, -1
GAP_OPEN, GAP_EXTEND = -12, -1


def seq_from_residues(residues):
    """Residue objects (MDAnalysis) -> one-letter string. Unknown names -> 'X'."""
    return "".join(THREE_TO_ONE.get(str(r.resname).upper(), "X") for r in residues)


NEG = -10**8


def align(ref, var):
    """Global alignment (Gotoh, affine gaps). Returns aligned index pairs.

    The result is a list of (i, j), 0-based positions in ref and var, for the
    columns where both sequences have a residue.

    Each row is filled with array operations.  M and X depend only on the row
    above, so they vectorise directly; Y depends on its own row, but unrolling
    its recurrence gives

        Y[i, j] = (j-1)*GE + max_{k <= j-1} ( b[k] - k*GE ),
        b[k]    = max(M[i, k], X[i, k]) + GO,

    which is a running maximum and so vectorises as well.
    """
    n, m = len(ref), len(var)

    M = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    X = np.full((n + 1, m + 1), NEG, dtype=np.int32)
    Y = np.full((n + 1, m + 1), NEG, dtype=np.int32)

    M[0, 0] = 0
    rows = np.arange(1, n + 1)
    X[1:, 0] = GAP_OPEN + (rows - 1) * GAP_EXTEND
    cols = np.arange(1, m + 1)
    Y[0, 1:] = GAP_OPEN + (cols - 1) * GAP_EXTEND

    ref_arr = np.frombuffer(ref.encode(), dtype=np.uint8)
    var_arr = np.frombuffer(var.encode(), dtype=np.uint8)
    kdec = cols - 1                       # 0 .. m-1

    for i in range(1, n + 1):
        s = np.where(ref_arr[i - 1] == var_arr, MATCH, MISMATCH).astype(np.int32)
        prev_best_diag = np.maximum(np.maximum(M[i - 1, :-1], X[i - 1, :-1]),
                                    Y[i - 1, :-1])
        M[i, 1:] = prev_best_diag + s

        X[i, 1:] = np.maximum(
            np.maximum(M[i - 1, 1:] + GAP_OPEN, X[i - 1, 1:] + GAP_EXTEND),
            Y[i - 1, 1:] + GAP_OPEN)

        b = np.maximum(M[i, :-1], X[i, :-1]) + GAP_OPEN      # index k = 0..m-1
        c = b - kdec * GAP_EXTEND
        Y[i, 1:] = kdec * GAP_EXTEND + np.maximum.accumulate(c)

    # traceback, recomputing the predecessor at each visited cell
    i, j = n, m
    state = int(np.argmax((M[n, m], X[n, m], Y[n, m])))
    pairs = []
    while i > 0 or j > 0:
        if state == 0:
            pairs.append((i - 1, j - 1))
            cand = (M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1])
            i, j, state = i - 1, j - 1, int(np.argmax(cand))
        elif state == 1:
            cand = (M[i - 1, j] + GAP_OPEN, X[i - 1, j] + GAP_EXTEND,
                    Y[i - 1, j] + GAP_OPEN)
            i, state = i - 1, int(np.argmax(cand))
        else:
            cand = (M[i, j - 1] + GAP_OPEN, X[i, j - 1] + GAP_OPEN,
                    Y[i, j - 1] + GAP_EXTEND)
            j, state = j - 1, int(np.argmax(cand))
        if i == 0 and j == 0:
            break
        if i == 0:
            state = 2
        elif j == 0:
            state = 1
    pairs.reverse()
    return pairs


_CACHE = {}


def reference_to_variant(ref_seq, var_seq):
    """{reference residue number (1-based) -> variant residue number (1-based)}

    Cached: the same pair of sequences is met once per replica of a variant.
    """
    key = (ref_seq, var_seq)
    if key not in _CACHE:
        _CACHE[key] = {i + 1: j + 1 for i, j in align(ref_seq, var_seq)}
    return _CACHE[key]


def map_domains(domains, ref_seq, var_seq, verbose=True):
    """Translate {name: (first, last)} from reference numbering to the variant.

    A boundary that was deleted in the variant is moved inwards to the nearest
    residue that is present, and that is reported.
    """
    m = reference_to_variant(ref_seq, var_seq)
    if not m:
        raise ValueError("sequence alignment produced no matches")
    out, notes = {}, []
    present = sorted(m)
    for name, (first, last) in domains.items():
        lo = next((r for r in present if r >= first and r <= last), None)
        hi = next((r for r in reversed(present) if r <= last and r >= first), None)
        if lo is None or hi is None:
            notes.append(f"{name}: no residue of {first}-{last} survives in this variant")
            continue
        out[name] = (m[lo], m[hi])
        if lo != first or hi != last:
            notes.append(f"{name}: reference {first}-{last} -> present {lo}-{hi}")
    if verbose:
        for n in notes:
            print(f"    note: {n}")
    return out
