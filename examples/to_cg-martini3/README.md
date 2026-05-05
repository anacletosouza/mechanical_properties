## Running Coarse-Grained Molecular Dynamics (Martini 3)

### Overview

This example includes the following input files:

* `carb.gro` — All-atom (AA) structure
* `carb.itp` — Topology corresponding to `carb.gro` (CHARMM36 force field)
* `beads_config.json` — Bead mapping definitions for generating coarse-grained (CG) models

---

### Prerequisites

Ensure that **`cg-martini3`** is properly installed and available in your environment.

---

### Generating Coarse-Grained Models

The `cg-martini3` tool can generate CG structures (`cg.gro`) and topologies (`cg.itp`) using either:

* **Randomized potentials** (useful for exploration or parameter testing)
* **Fixed potentials** (recommended for reproducibility and controlled studies)

You may adjust all parameters according to your specific system and research goals.

---

## 1. Using Random Potentials

In this mode, bonded interaction parameters are randomly sampled within specified ranges.

### Example: Geometry-Based Bead Position (`geom`)

```bash
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT_RANDOM_GEOM \
  --beads_position geom \
  --aa_itp carb.itp \
  --max_distance 5 \
  --tolerance 0.5 \
  --exclusion "all" \
  --force_application "random=[1250,20;25,5]"
```

### Example: Center-of-Mass Bead Position (`com`)

```bash
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT_RANDOM_COM \
  --beads_position com \
  --aa_itp carb.itp \
  --max_distance 5 \
  --tolerance 0.5 \
  --exclusion "all" \
  --force_application "random=[1250,20;25,5]"
```

---

## 2. Using Fixed Potentials

In this mode, bonded interaction parameters are explicitly defined.

### Example: Geometry-Based Bead Position (`geom`)

```bash
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT_FIX_GEOM \
  --beads_position geom \
  --aa_itp carb.itp \
  --max_distance 5 \
  --tolerance 0.5 \
  --exclusion "all" \
  --force_application "fix=[1250;25]"
```

### Example: Center-of-Mass Bead Position (`com`)

```bash
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT_FIX_COM \
  --beads_position com \
  --aa_itp carb.itp \
  --max_distance 5 \
  --tolerance 0.5 \
  --exclusion "all" \
  --force_application "fix=[1250;25]"
```

---

## 3. Bond Connectivity Modes (`--cycle_restr`)

The `--cycle_restr` parameter controls how internal bonds within each residue are determined:

### a) Default Mode (`none`) - Preserve Original ITP Connections

No modifications are made to the original ITP bonds. All connections defined in the AA topology are preserved exactly as specified.

```bash
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT \
  --beads_position com \
  --aa_itp carb.itp \
  --cycle_restr "none"
```

### b) Cycle Mode (`fix=N,mode=cycle`) - Create Ring Structures

Optimizes internal connections to form cycles of specified size (N=3,4,5...). This mode:
- Finds existing cycles in ITP connections
- If no cycle exists, creates one using minimum distance
- Connects branch beads to the cycle prioritizing existing ITP connections
- Preserves original connections for residues with ≤ N beads

```bash
# Create 3-member cycles (triangles)
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT \
  --beads_position com \
  --aa_itp carb.itp \
  --cycle_restr "fix=3,mode=cycle"

# Create 4-member cycles (squares/rings)
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT \
  --beads_position com \
  --aa_itp carb.itp \
  --cycle_restr "fix=4,mode=cycle"
```

### c) Linear Mode (`mode=linear`) - Create Linear Chains

Forces all residues to form linear chains using Minimum Spanning Tree (MST) based on shortest distances between beads. This mode:
- Creates N-1 bonds for N beads in each residue
- Ignores original cycle structures
- Connects beads based purely on spatial proximity

```bash
cg-martini3 \
  --input_gro carb.gro \
  --input_beads_definitions beads_config.json \
  --output_dir OUTPUT \
  --beads_position com \
  --aa_itp carb.itp \
  --cycle_restr "mode=linear"
```

---

### Parameter Notes

* `--beads_position`:
  * `geom` → geometric center of atoms
  * `com` → center of mass

* `--max_distance`:
  Maximum distance (Å) to define bonds between beads (default: 5.0)

* `--tolerance`:
  Flexibility margin for bond detection (default: 0.5)

* `--force_application`:
  * `random=[...]` → generates stochastic potentials for bonds, angles and dihedrals
  * `fix=[...]` → uses fixed values for bonded interactions (same for all)

* `--exclusion "all"`:
  Applies exclusion rules to all bead pairs

* `--cycle_restr`:
  * `"none"` (default) → Preserves original ITP connections
  * `"fix=N,mode=cycle"` → Creates cycles of size N (N=3,4,5...)
  * `"mode=linear"` → Forces linear chains for all residues

---

### Output Files

After successful execution, the following directory structure is created:

```
OUTPUT/
├── JSON/
│   └── beads_definition.json      # Bead definitions
├── GRO/
│   ├── carb.gro                   # Original AA coordinates
│   ├── cg.gro                     # CG bead coordinates
│   └── cg_renamed.gro             # Renamed CG coordinates (optional)
├── NDX/
│   ├── cg.ndx                     # GROMACS index file
│   ├── cg.map                     # Mapping file (AA atoms → CG beads)
│   ├── bonds.ndx                  # Bond definitions (internal + external)
│   ├── angles.ndx                 # Angle definitions
│   ├── dihedrals.ndx              # Dihedral definitions
│   └── connectivity_report.txt    # Detailed connectivity report
└── ITP/
    ├── carb_cg.itp                # CG topology (incomplete)
    └── final_cg.itp               # Final complete topology
```

---

### Recommendations

* Use **random potentials** for exploratory simulations or parameter space scanning.
* Use **fixed potentials** for reproducible simulations and final production runs.
* Use **`--cycle_restr "none"`** (default) when you trust the original ITP connectivity.
* Use **`--cycle_restr "fix=3,mode=cycle"`** for ring-containing molecules (e.g., sugars, cyclic peptides).
* Use **`--cycle_restr "mode=linear"`** for linear polymers or when you want to simplify connectivity.
* Always check the `connectivity_report.txt` to verify bond assignments before running simulations.

