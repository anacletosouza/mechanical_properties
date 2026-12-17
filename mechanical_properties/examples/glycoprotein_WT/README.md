# Example: glycosylated homotrimer

A CHARMM-GUI reference and a homology model, enough to run the whole
structure-building pipeline end to end.

| file | what it is |
|---|---|
| `WT.gro`, `WT.pdb` | reference coordinates, protein + glycans, 72,886 atoms |
| `PROA_WT.itp`, `PROB_WT.itp`, `PROC_WT.itp` | reference topology, one moleculetype per chain |
| `target.pdb` | the homologue to build: 3 chains, heavy atoms only, no glycans, no topology |

## 1. Transfer the parameterisation

```bash
mec-property glycotransfer \
    --ref-itp PROA_WT.itp PROB_WT.itp PROC_WT.itp \
    --ref-coords WT.gro \
    --target-pdb target.pdb \
    --map A=PROA B=PROB C=PROC \
    --out-dir built
```

Writes `built/toppar/PRO?.itp`, `built/target_glycosylated.gro` and the
minimisation inputs. About 35 s. 69 glycosylation sites are carried over and
the missing hydrogens are rebuilt.

## 2. Check the cysteines

```bash
mec-property disulfides --top built/toppar/PRO?.itp \
                        --coords built/target_glycosylated.gro
```

On this reference that reports 45 SG-SG pairs at ~0.20 nm with no bond in the
topology, because `WT` was built with every cysteine free. Reporting is all it
does unless you pass `--apply`, since the point of a transfer is to preserve
the reference's characteristics. See the note in the main README.

## 3. Put it in a membrane

With an assembled membrane system whose solute is a homologue of this one:

```bash
mec-property swap-homolog \
    --system solv_ions.gro \
    --target built/target_glycosylated.gro \
    --target-top built/toppar/PRO?.itp \
    --output system_swapped.gro \
    --aligned-target target_aligned.gro
```

`target_aligned.gro` is the homologue alone in the reference's box, for
checking the placement in VMD before committing to the full system.

## Notes on this particular example

* `WT.pdb` has a blank chain-ID column, so chain splitting cannot use it.
  Pass `--ref-top` and the chains are taken from the moleculetypes instead,
  which is exact.
* `target.pdb` carries no hydrogens; glycotransfer rebuilds them.
