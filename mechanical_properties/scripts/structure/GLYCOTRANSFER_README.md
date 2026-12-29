# glycotransfer

Transfer a CHARMM-GUI glycoprotein parameterisation from a reference system
that already has one onto a homologous structure that has none.

Written for the case of two variants of the same glycoprotein: one built and
parameterised in CHARMM-GUI, the other a homology model with coordinates only.
It is not specific to that case — any pair of homologues works, with any
glycans, any number of chains and any numbering.

## What it does

**Input**

* the reference `.itp` files (one `[ moleculetype ]` per protein chain, with
  its glycans inside the same moleculetype, as CHARMM-GUI writes them);
* a reference coordinate file (`.gro`) that contains those glycans;
* the target structure as a PDB, protein only, no topology.

**Output**, in `--out-dir`

| file | contents |
|---|---|
| `toppar/PRO?.itp` | full topology per target chain, glycans included |
| `toppar/PRO?_posre.itp` | position restraints, split out for `#include` |
| `topol.top` | master topology |
| `target_glycosylated.gro` | all-atom coordinates, protein + glycans |
| `target_glycosylated.pdb` | the same, as PDB |
| `em_restrained.mdp`, `em_free.mdp` | minimisation inputs for the refinement that must follow |
| `glycotransfer.log` | everything the run reported |

## How the transfer works

Two properties of a CHARMM-GUI / FF-converter topology make this exact rather
than approximate.

**1. No explicit parameters.** Every line of `[ bonds ]`, `[ pairs ]`,
`[ angles ]`, `[ dihedrals ]` and `[ cmap ]` carries atom indices and a
function type only; GROMACS resolves the parameters from the force field by
atom type at `grompp` time. A term may therefore be placed on a residue of a
different type, as long as the atom types come from a template of the right
type.

**2. The bond graph determines most of the topology.** Angles, 1-4 pairs and
proper dihedrals follow from `[ bonds ]` alone. Verified on the reference used
to develop this: regenerating them reproduced all 45406 angles, 66239 pairs
and 67725 proper dihedrals of one protomer, with no term missing and none
added.

So the transfer only moves the chemistry the graph does not imply — atom
types, charges, bonds, improper dihedrals, CMAP terms, position restraints
and the glycan ring dihedral restraints — and rebuilds the rest. What cannot
be derived is moved as a **residue-context pattern**: the residue offsets a
term spans, the atom name in each slot, and the residue names of that window.
A pattern is instantiated wherever the target's residues match. Where a
mutation creates an adjacent residue pair the reference never had, a
name-only fallback applies, but only for terms spanning more than one residue
and only when the result is consistent with the target's own bond graph.

### Residue variants follow the reference, and nothing else

Templates are taken from the **aligned** reference residue whenever it is of
the same type and carries no patch of its own. That is what preserves
context-dependent variants. A cysteine aligned to a reference cystine gets the
cystine parameters (`SG` type `SM`, no `HG1`) and its `SG-SG` bond; one
aligned to a free cysteine gets the free-cysteine parameters (`SG` type `S`,
with `HG1`) and no bond. Nothing about disulfides is hard-coded: they are
read out of the reference as bonds spanning more than four residues and
carried through the alignment.

Patches are derived the same way, by differencing a modified residue against
the modal form of its type. For the reference this recovered, with no table
in the code:

```
glyc ASN:ND2   del HD21; mod CB,CG,HB1,HB2,HD22,ND2,OD1      (NGLB)
glyc SER:OG    del HG1;  mod CB,OG                            (SGPA)
glyc THR:OG1   del HG1;  mod CB,OG1                           (TGPA)
nter MET       del HN;   add HT1,HT2,HT3; mod CA,HA,N         (NTER)
cter TYR       del O;    add OT1,OT2;      mod C              (CTER)
```

### Sites are matched by alignment, not by number

The two constructs are aligned residue by residue (Needleman-Wunsch, affine
gaps), so deletions and insertions are handled and the numbering of the two
need not agree.

### Glycans are named, not just counted

Each glycan is named in the Oxford shorthand, derived from its linkage graph:
`M5`, `FA2`, `A2`, `FA2G2S1`, `Hybrid G1`, `FA4G4S1`, `O-glycan`, and so on.
Antennae are counted off the graph rather than from the composition, which is
what gets structures right where a mannose sits inside an antenna: such a
glycan has more than three mannoses and is still complex, not hybrid.

## How the coordinates are built

**Hydrogens and any missing heavy atom** are placed by *local-frame transfer*:
the atom's position is expressed in an orthonormal frame built from three of
its bonded neighbours in the reference, and that frame is rebuilt in the
target. Because the frame comes from three real atoms, bond lengths, angles
and chirality come from the reference rather than from a guess.

Three safeguards matter here, and all three were put in because leaving them
out produced visibly wrong atoms:

* **A donor of a different residue type may supply backbone atoms only.** Atom
  names are not unique across residue types — HSD and ARG both have an `HD2`,
  on entirely different atoms — so at a mutated position the aligned reference
  residue is restricted to the backbone and the side chain comes from a
  template of the *new* type. Without this, ARG `HD2` was placed with the
  geometry of a histidine ring hydrogen, 3.4 A from its own carbon.
* **Anchors stay within four bonds** of the atom being placed, so the frame is
  built from atoms whose geometry relative to it is rigid. A distant anchor
  lets a torsional difference between donor and target throw the atom off.
* **Every placement is checked against the donor's bond lengths** and a frame
  that does not reproduce them to within 0.02 nm is rejected in favour of the
  next candidate trio.

**The glycan** is placed by superposing the three reference atoms that define
the attachment frame (for an N-glycan: `CB`, `CG`, `ND2`) onto their target
counterparts. This reproduces the glycosidic bond length, both bond angles and
the amide improper exactly. The one freedom left — rotation about the
glycosidic bond — is a search variable.

## Acceptor orientation and packing

An ASN, SER or THR acceptor in a homology model often points into the protein,
where a glycan cannot go. Sites are therefore packed by **rigid-body Monte
Carlo**: one glycan is mobile while the protein and every other glycan are
fixed, and sites are revisited in sweeps until no overlap is left anywhere, so
each glycan ends up placed against the others as they finally stand rather
than as they started.

The moving group is the glycan tree plus the acceptor side chain from `CB`
outwards. Its internal geometry never changes, so the search runs over the
acceptor torsions (chi1, chi2) and the glycosidic torsion only — **no bond
length or angle can be distorted, and the backbone cannot move**. What comes
out is a rotamer of the same residue carrying a rigid copy of the reference
glycan.

The objective is a soft-core overlap of heavy atoms plus a penalty for
pointing inwards. Overlap is measured against the real glycan rather than a
probe, and the acceptor's own 1-2, 1-3 and 1-4 partners are excluded from it —
without that exclusion the bonded contacts put a large constant floor under
every site's score and every site looks clashed.

That exclusion is computed for the moving group as a whole, which is fast but
drops a few contacts it should keep: the backbone `N` of the acceptor's own
residue lies within three bonds of `CB`, so it would vanish from the score
even though it is five bonds from `OD1` and can genuinely collide with it.
Those pairs are therefore recovered one by one and scored explicitly. Without
it the search happily rotated chi1 into a conformation with `N` 2.35 A from
`OD1`.

Metropolis with geometric annealing: sigma 60 deg to 5 deg, temperature
0.05 to 5e-4. `--mc-seed` makes a run reproducible.

## This is a starting structure, not a finished one

The search moves torsions only, so the result has ideal internal geometry and
no steric overlap, but it has not been relaxed against the force field. Run
the two supplied minimisations before anything else:

```bash
gmx grompp -f em_restrained.mdp -c target_glycosylated.gro -p topol.top -o em1.tpr -r target_glycosylated.gro
gmx mdrun -deffnm em1
gmx grompp -f em_free.mdp -c em1.gro -p topol.top -o em2.tpr
gmx mdrun -deffnm em2
```

The first holds the protein heavy atoms and the glycan rings while the grafted
sugars and the rebuilt hydrogens relax; the second is unrestrained. Build the
membrane and solvate after that, not before.

`grompp` is also the real test of the topology: this tool checks what it can
without it (indices in range, no repeated atom in a term, one connected
molecule, integer total charge, a round-trip against the reference), but only
`grompp` resolves every atom type against the force field.

## Usage

```bash
python glycotransfer.py \
    --ref-itp    reference/toppar/PROA.itp \
                 reference/toppar/PROB.itp \
                 reference/toppar/PROC.itp \
    --ref-coords reference/step5_input.gro \
    --target-pdb target_model.pdb \
    --map        A=PROA B=PROB C=PROC \
    --out-dir    target_AA
```

`--ref-itp` must list the molecules in the order they appear in
`--ref-coords`; the run checks this atom by atom and stops if it disagrees.
`--map` says which reference chain each target chain is transferred from,
which matters when protomers carry different glycans at the same site.

### Self-test

Rebuilds the reference from itself and checks that every atom and every bonded
term comes back identical. Run it once on any new reference before trusting a
transfer:

```bash
python glycotransfer.py --ref-itp ... --ref-coords ... --self-test
```

### Options worth knowing

| option | default | meaning |
|---|---|---|
| `--mc-sweeps` | 6 | passes over all sites |
| `--mc-steps` | 400 | Monte Carlo steps per site per sweep |
| `--mc-seed` | 20251217 | random seed |
| `--clash-tolerance` | 0.80 | fraction of the vdW radius sum below which a heavy-atom contact counts as overlap |
| `--cos-cut` | 0.34 | widest acceptor/outward angle still counted as outward (~70 deg) |
| `--local-radius` | 4.0 | nm; environment built around each site for the clash term |
| `--no-reorient` | off | freeze the acceptor torsions, move only the glycosidic one |

## Limits

* One `[ moleculetype ]` per chain, with the glycans inside it, as CHARMM-GUI
  writes them. Glycans as separate moleculetypes are not handled.
* Every residue type in the target must occur somewhere in the reference,
  otherwise there is no template for it. The run says which residue is
  missing.
* Insertion codes in the target PDB are refused; renumber first.
* A residue type the reference holds in several parameter variants is
  reported, and the aligned residue's own variant is used where there is one.
* The glycan is rigid. Its conformation is the reference's, relaxed only in
  the acceptor and glycosidic torsions. If a site is too crowded for the
  reference conformer, the run reports the residual overlap rather than
  distorting the sugar; minimisation and equilibration are what resolve it.
* Lipids, water and ions are not carried over. Rebuild the membrane after the
  transfer.

## Files

```
glycotransfer.py    CLI and the whole pipeline
gt_topology.py      topology parsing, transfer, glycan nomenclature, checks
gt_geometry.py      coordinate readers/writers, frame transfer, torsions,
                    clash scoring, Monte Carlo
```

Needs Python 3.8+, NumPy and SciPy. Nothing else — GROMACS is not called.
