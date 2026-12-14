# Mec_Property: Mechanical Properties Analysis Toolkit for molecular dynamics analysis

<div align="center">

![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)
![MDAnalysis](https://img.shields.io/badge/MDAnalysis-Compatible-green.svg)
![GROMACS](https://img.shields.io/badge/GROMACS-Supported-orange.svg)
![License](https://img.shields.io/badge/License-MIT-red.svg)
![Status](https://img.shields.io/badge/Status-Active-success.svg)

### Structural, Dynamical and Mechanical Analysis of Molecular Dynamics Simulations

*Automated workflows for RMSD, RMSF, DCCM, PCA/FEL, Rotational Dynamics and Vector-Based Structural Analyses*

</div>

---

# Overview

**Mechanical Properties Analysis Toolkit** (`mec-property` v1.2.0+) is a Python package designed for the automated extraction of structural, dynamical, and mechanical properties from Molecular Dynamics (MD) simulations.

The package contains examples of Spike protein (WT, Delta and Omicron) MD trajectories from 0 to 500 ns (**4 independent replicates** each).

The toolkit was developed for the analysis of large biomolecular systems, including:

* Viral glycoproteins
* Membrane proteins
* Multimeric protein assemblies
* Protein complexes
* Coarse-grained and atomistic simulations

Built on top of **MDAnalysis**, the package provides reproducible command-line workflows that generate publication-quality figures (using color-blind-safe Okabe-Ito palettes and physical units), statistical reports, and structural interpretations directly from MD trajectories.

---

# Features

## Structural Analysis

* Root Mean Square Deviation (RMSD)
* Root Mean Square Fluctuation (RMSF)
* Dynamic Cross-Correlation Matrix (DCCM)

## Conformational Landscape

* Principal Component Analysis (PCA)
* Free Energy Landscape (FEL) - Histogram-based
* **Free Energy Landscape (FEL) - Kernel Density Estimation (KDE)**
* Eigenvalue and variance decomposition

## Mechanical Properties

* Rotational diffusion coefficient ($D_{\text{rot}}$) and orientational correlation time ($\tau_c$)
* Angular velocity ($\omega$)
* Torque calculations
* Angular momentum ($L$)
* Rotational kinetic energy ($E_{\text{rot}}$)

## Structural Geometry

* Vector-angle analysis ($\theta_1, \theta_2, \theta_3$, global tilt)
* Domain orientation measurements
* Intrinsic rotational vectors

## Visualization

* Publication-ready figures (PNG and SVG outputs)
* Color-blind-safe Okabe-Ito styling with per-replica line styles
* PyMOL integration
* TSV statistical summaries

---

# Installation

Clone the repository:

```bash
git clone https://github.com/anacletosouza/mechanical_properties.git

cd mechanical_properties
```

Install the dependencies and the package in editable mode (requires version `1.2.0` or later):

```bash
rm -rf build *.egg-info
python -m pip install -e .
```

Verify installation and version:

```bash
mec-property --version
mec-property --help
```

---

# Typical Analysis Workflow

```text
                  Molecular Dynamics
                           │
                           ▼
                Trajectory Preparation
                           │
                           ▼
                     Alignment/Fitting
                           │
        ┌──────────────────┼──────────────────┐
        ▼                  ▼                  ▼
      RMSD               RMSF               DCCM
        │                  │                  │
        └──────────┬───────┴──────────┬───────┘
                   ▼                  ▼
                 PCA              FEL
                   │
                   ▼
          Structural Interpretation
                   │
                   ▼
          Mechanical Characterization
```

---

# Example System & Residue Numbering

The examples below were performed using the trimeric SARS-CoV-2 Spike glycoprotein across **four independent replicas** (`rep1` to `rep4`) for **WT**, **Delta**, and **Omicron**.

## Chain Definitions & Residue Shift

`Mec_Property` addresses residues by their 1-based position within each chain (`min_resid + n - 1`). Because **Delta** and **Omicron** contain NTD deletions relative to **WT**, their chains are shorter (1269 residues vs. 1273 in WT). For all structural landmarks below, chain position $n$ in Delta and Omicron corresponds to canonical Spike residue $n + 3$. Therefore, a **shift of `-3`** is applied to Delta and Omicron residue indices so that equivalent Spike residues are compared across all three lineages.

| Variant | Chains | Residues per Chain | Index Shift (`shift_of`) |
| ------- | ------ | ------------------ | ------------------------ |
| WT      | A, B, C | 1–1273            | `0`                      |
| Delta   | A, B, C | 1–1269            | `-3`                     |
| Omicron | A, B, C | 1–1269            | `-3`                     |

## Functional Domains (Canonical Spike Numbering)

| Domain  | WT Residues | Delta / Omicron Chain Indices (`-3` shift) |
| ------- | ----------- | ------------------------------------------ |
| NTD     | 14–305      | 11–302                                     |
| RBD     | 332–531     | 329–528                                    |
| SD1/SD2 | 542–685     | 539–682                                    |
| HR1     | 912–984     | 909–981                                    |
| HR2     | 1163–1213   | 1160–1210                                  |

---

# RMSD Analysis

## Description

Backbone Root Mean Square Deviation (RMSD) was calculated across the full trajectory (`0` to `500 ns`) to quantify global structural stability across four independent replicas for each Spike variant. All three protomers were analyzed simultaneously using their respective chain lengths (`1273` for WT; `1269` for Delta and Omicron).

---

## WT

```bash
mec-property rmsd \
  --tpr_files wt/wt_rep1_analysis/fit_ref.tpr wt/wt_rep2_analysis/fit_ref.tpr wt/wt_rep3_analysis/fit_ref.tpr wt/wt_rep4_analysis/fit_ref.tpr \
  --xtc_files wt/wt_rep1_analysis/md_center_fit.xtc wt/wt_rep2_analysis/md_center_fit.xtc wt/wt_rep3_analysis/md_center_fit.xtc wt/wt_rep4_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:protomer_A=1:1273;B:protomer_B=1:1273;C:protomer_C=1:1273" \
  --start_time_ps 0 \
  --output mecprop_figures/RMSD/wt
```

## Delta

```bash
mec-property rmsd \
  --tpr_files delta/delta_rep1_analysis/fit_ref.tpr delta/delta_rep2_analysis/fit_ref.tpr delta/delta_rep3_analysis/fit_ref.tpr delta/delta_rep4_analysis/fit_ref.tpr \
  --xtc_files delta/delta_rep1_analysis/md_center_fit.xtc delta/delta_rep2_analysis/md_center_fit.xtc delta/delta_rep3_analysis/md_center_fit.xtc delta/delta_rep4_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1269,B:1269,C:1269" \
  --residue_selection "A:protomer_A=1:1269;B:protomer_B=1:1269;C:protomer_C=1:1269" \
  --start_time_ps 0 \
  --output mecprop_figures/RMSD/delta
```

## Omicron

```bash
mec-property rmsd \
  --tpr_files omicron/omicron_rep1_analysis/fit_ref.tpr omicron/omicron_rep2_analysis/fit_ref.tpr omicron/omicron_rep3_analysis/fit_ref.tpr omicron/omicron_rep4_analysis/fit_ref.tpr \
  --xtc_files omicron/omicron_rep1_analysis/md_center_fit.xtc omicron/omicron_rep2_analysis/md_center_fit.xtc omicron/omicron_rep3_analysis/md_center_fit.xtc omicron/omicron_rep4_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1269,B:1269,C:1269" \
  --residue_selection "A:protomer_A=1:1269;B:protomer_B=1:1269;C:protomer_C=1:1269" \
  --start_time_ps 0 \
  --output mecprop_figures/RMSD/omicron
```

### Generated Outputs

```text
RMSD/<variant>/
├── TSV/
├── FIGURES/
├── PNG/
├── SVG/
└── report.txt
```

---

# RMSF & DCCM Analysis

## Description

Root Mean Square Fluctuation (RMSF) and Dynamic Cross-Correlation Matrix (DCCM) analyses were performed from `0` to `500 ns` across the functional domains:

* **NTD** (14–305 in WT; 11–302 in Delta/Omicron)
* **RBD** (332–531 in WT; 329–528 in Delta/Omicron)
* **SD1/SD2** (542–685 in WT; 539–682 in Delta/Omicron)
* **HR1** (912–984 in WT; 909–981 in Delta/Omicron)
* **HR2** (1163–1213 in WT; 1160–1210 in Delta/Omicron)

---

## WT Example (RMSF & DCCM)

```bash
# RMSF
mec-property rmsf \
  --tpr_files wt/wt_rep1_analysis/fit_ref.tpr wt/wt_rep2_analysis/fit_ref.tpr wt/wt_rep3_analysis/fit_ref.tpr wt/wt_rep4_analysis/fit_ref.tpr \
  --xtc_files wt/wt_rep1_analysis/md_center_fit.xtc wt/wt_rep2_analysis/md_center_fit.xtc wt/wt_rep3_analysis/md_center_fit.xtc wt/wt_rep4_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:NTD=14:305,RBD=332:531,SD1SD2=542:685,HR1=912:984,HR2=1163:1213" \
  --start_time_ps 0 \
  --output mecprop_figures/RMSF/wt

# DCCM
mec-property dccm \
  --tpr_files wt/wt_rep1_analysis/fit_ref.tpr wt/wt_rep2_analysis/fit_ref.tpr wt/wt_rep3_analysis/fit_ref.tpr wt/wt_rep4_analysis/fit_ref.tpr \
  --xtc_files wt/wt_rep1_analysis/md_center_fit.xtc wt/wt_rep2_analysis/md_center_fit.xtc wt/wt_rep3_analysis/md_center_fit.xtc wt/wt_rep4_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:NTD=14:305,RBD=332:531,SD1SD2=542:685,HR1=912:984,HR2=1163:1213" \
  --start_time_ps 0 \
  --output mecprop_figures/DCCM/wt
```

---

# Principal Component Analysis (PCA) & Free Energy Landscape (FEL)

## Description

PCA was used to identify dominant collective motions of the Spike ectodomain, and the first two principal components were used to construct Free Energy Landscapes (FEL) via either histogram binning (`pca`) or Gaussian Kernel Density Estimation (`pca-fel-kde`).

### Analysis Parameters

| Parameter         | Value           |
| ----------------- | --------------- |
| Temperature       | 310 K           |
| Start time        | 10 ns (10000 ps)|
| End time          | 500 ns (500000 ps)|
| Bins (histogram)  | 50 × 50         |
| Alignment         | Cα atoms        |

---

## Example (Histogram-based)

```bash
mec-property pca \
  --tpr_files wt/wt_rep1_analysis/fit_ref.tpr \
  --xtc_files wt/wt_rep1_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A=1:1140;B=1:1140;C=1:1140" \
  --start_time_ps 10000 \
  --temperature 310 \
  --bins 50 \
  --output PCA_FEL/wt_rep1
```

---

# PCA with Free Energy Landscape using Kernel Density Estimation (PCA-FEL-KDE)

## Description

The `pca-fel-kde` subcommand constructs Free Energy Landscapes using **Kernel Density Estimation (KDE)** on single trajectories at a time:

$$\Delta G(\text{PC}_1, \text{PC}_2) = -RT \ln[\rho(\text{PC}_1, \text{PC}_2)]$$

where $R = 0.0019872041\text{ kcal}\cdot\text{mol}^{-1}\cdot\text{K}^{-1}$, $T = 310\text{ K}$, and $\rho$ is the Gaussian KDE probability density.

### Key Parameters

| Parameter | Description | Default | Effect |
|-----------|-------------|---------|---------|
| `--bw_method` | Bandwidth method | `"scott"` | Controls smoothness (`scott`, `silverman`, or float) |
| `--grid_resolution` | Grid points per dimension | `200` | Resolution of the FEL surface |
| `--padding` | Padding around data | `0.0` | Extra space around the landscape |
| `--temperature` | Temperature (K) | `310` | $RT$ factor for energy scaling |

### Examples

#### Standard Per-Replica KDE-based FEL Analysis

```bash
mec-property pca-fel-kde \
  --tpr_file wt/wt_rep1_analysis/fit_ref.tpr \
  --xtc_file wt/wt_rep1_analysis/md_center_fit.xtc \
  --temperature 310 \
  --start_time_ps 10000 \
  --end_time_ps 500000 \
  --output mecprop_figures/PCA_FEL/wt/rep1
```

#### Advanced Analysis with Custom Parameters

```bash
mec-property pca-fel-kde \
  --tpr_file delta/delta_rep1_analysis/fit_ref.tpr \
  --xtc_file delta/delta_rep1_analysis/md_center_fit.xtc \
  --temperature 310 \
  --start_time_ps 10000 \
  --end_time_ps 500000 \
  --bw_method silverman \
  --grid_resolution 300 \
  --padding 0.05 \
  --xmin -15 --xmax 15 \
  --ymin -12 --ymax 12 \
  --time_chosen_ns 30 100 300 450 \
  --output PCA_FEL_KDE/delta_rep1 \
  --save_grid \
  --save_points
```

### Output Files

```text
mecprop_figures/PCA_FEL/wt/rep1/
├── pca_scores.tsv              # PCA scores over time
├── explained_variance.tsv      # Variance explained by each PC
├── mean_coordinates.npy        # Mean coordinates for reconstruction
├── fel_grid_data.tsv           # FEL values on grid (if --save_grid)
├── fel_point_data.tsv          # FEL values at trajectory points (if --save_points)
├── FEL_temporal_direction.png  # FEL plot (PNG, high resolution)
└── FEL_temporal_direction.svg  # FEL plot (SVG, vector format)
```

---

# Vector Angle Analysis

## Structural Vectors & Pivots

Angles are calculated across the entire trajectory (`0` to `500 ns`) between consecutive stalk segments as well as the global ectodomain tilt (`tilt_vTM_v3`). The pivot of each vector is set to the **C-terminal residue** of its range on **chain C**. For Delta and Omicron, all residue numbers below are shifted by `-3`.

| Vector | WT Residues | Delta / Omicron Indices (`-3`) | Pivot (WT / Variants) |
| ------ | ----------- | ------------------------------ | --------------------- |
| `vTM`  | 1214–1254   | 1211–1251                      | `C:1254` / `C:1251`   |
| `v1`   | 1172–1202   | 1169–1199                      | `C:1202` / `C:1199`   |
| `v2`   | 1144–1158   | 1141–1155                      | `C:1158` / `C:1155`   |
| `v3`   | 14–1138     | 11–1135                        | `C:1138` / `C:1135`   |

## Angular Metrics

```text
theta1_vTM_v1 = angle(vTM, v1)
theta2_v1_v2  = angle(v1, v2)
theta3_v2_v3  = angle(v2, v3)
tilt_vTM_v3   = angle(vTM, v3)
```

Using `--complement_theta`, the reported angle is:

```text
θ_reported = 180° − θ
```

so that larger values indicate greater alignment between consecutive segments. By default, distributions are plotted in frames per bin (pass `--normalize` to plot probability densities).

---

## Examples

### WT (`theta1_vTM_v1`)

```bash
mec-property angle \
  --tpr_files wt/wt_rep1_analysis/fit_ref.tpr wt/wt_rep2_analysis/fit_ref.tpr wt/wt_rep3_analysis/fit_ref.tpr wt/wt_rep4_analysis/fit_ref.tpr \
  --xtc_files wt/wt_rep1_analysis/md_center_fit.xtc wt/wt_rep2_analysis/md_center_fit.xtc wt/wt_rep3_analysis/md_center_fit.xtc wt/wt_rep4_analysis/md_center_fit.xtc \
  --time_start_ps 0 \
  --time_end_ps 500000 \
  --chains_vector_v1 "A:1214:1254,B:1214:1254,C:1214:1254" \
  --chains_vector_v2 "A:1172:1202,B:1172:1202,C:1172:1202" \
  --pivot_v1 "C:1254" \
  --pivot_v2 "C:1202" \
  --complement_theta \
  --label "WT · theta1_vTM_v1" \
  --output_dir mecprop_figures/ANGLES/WT/theta1_vTM_v1
```

### Delta / Omicron (`theta1_vTM_v1` with `-3` shift)

```bash
mec-property angle \
  --tpr_files delta/delta_rep1_analysis/fit_ref.tpr delta/delta_rep2_analysis/fit_ref.tpr delta/delta_rep3_analysis/fit_ref.tpr delta/delta_rep4_analysis/fit_ref.tpr \
  --xtc_files delta/delta_rep1_analysis/md_center_fit.xtc delta/delta_rep2_analysis/md_center_fit.xtc delta/delta_rep3_analysis/md_center_fit.xtc delta/delta_rep4_analysis/md_center_fit.xtc \
  --time_start_ps 0 \
  --time_end_ps 500000 \
  --chains_vector_v1 "A:1211:1251,B:1211:1251,C:1211:1251" \
  --chains_vector_v2 "A:1169:1199,B:1169:1199,C:1169:1199" \
  --pivot_v1 "C:1251" \
  --pivot_v2 "C:1199" \
  --complement_theta \
  --label "DELTA · theta1_vTM_v1" \
  --output_dir mecprop_figures/ANGLES/DELTA/theta1_vTM_v1
```

---

# Rotational Dynamics

## Description

Global rotational properties were calculated from **10 to 500 ns** (`--start_time_ps 10000 --end_time_ps 500000`), dropping the first 10 ns of equilibration, with **1 rotational degree of freedom** (`--df_rot 1`, corresponding to $\langle\theta^2\rangle = 2 D_{\text{rot}} t$).

The analysis provides:

* Angular Momentum ($L$)
* Angular Velocity ($\omega$)
* Rotational Kinetic Energy ($E_{\text{rot}}$)
* Torque ($\tau$)
* Precession Angle
* Rotational Diffusion Coefficient ($D_{\text{rot}}$) and Orientational Correlation Time ($\tau_c$)

> **Important Note on Trajectory Fitting:** If `md_center_fit.xtc` was rotationally superimposed (`gmx trjconv -fit rot+trans`), global tumbling has been removed from the trajectory and the rotational observables reflect internal domain motions rather than rigid-body rotation of the whole glycoprotein.

---

## Example

```bash
mec-property rotation \
  --tpr_files wt/wt_rep1_analysis/fit_ref.tpr wt/wt_rep2_analysis/fit_ref.tpr wt/wt_rep3_analysis/fit_ref.tpr wt/wt_rep4_analysis/fit_ref.tpr \
  --xtc_files wt/wt_rep1_analysis/md_center_fit.xtc wt/wt_rep2_analysis/md_center_fit.xtc wt/wt_rep3_analysis/md_center_fit.xtc wt/wt_rep4_analysis/md_center_fit.xtc \
  --start_time_ps 10000 \
  --end_time_ps 500000 \
  --df_rot 1 \
  --selection "all" \
  --label "WT" \
  --output_dir mecprop_figures/ROTATION/wt
```

---

# Batch Reproduction Script (`run_mecproperty.sh`)

A complete bash workflow (`run_mecproperty.sh`) is provided to regenerate all figures and summary tables across all 4 replicas of WT, Delta, and Omicron:

```bash
# Run core analyses (Angles, Rotational Dynamics, RMSD, and Angle Scatter plots)
bash run_mecproperty.sh

# Also run optional analyses (RMSF, DCCM, and per-replica PCA-FEL-KDE)
RUN_EXTRA=1 bash run_mecproperty.sh

# Custom root path, output directory, or probability density normalization
NORMALIZE=1 bash run_mecproperty.sh /path/to/root mecprop_figures
```

---

# Output Structure

```text
mecprop_figures/
├── ANGLES/
│   ├── WT/
│   │   ├── theta1_vTM_v1/
│   │   ├── theta2_v1_v2/
│   │   ├── theta3_v2_v3/
│   │   └── tilt_vTM_v3/
│   │       ├── TSV/
│   │       │   ├── summary.tsv
│   │       │   └── angular_msd_v*.tsv
│   │       └── FIGURES/
│   ├── DELTA/
│   ├── OMICRON/
│   └── SCATTER/
├── ROTATION/
│   └── <variant>/
│       ├── TSV/
│       │   ├── summary.tsv
│       │   └── diffusion_summary.tsv
│       ├── FIGURES/
│       └── report.txt
└── RMSD/
    └── <variant>/
```

---

# Supported Systems

The toolkit has been extensively tested on:

* SARS-CoV-2 Spike Glycoprotein
* Viral Envelope Proteins
* Membrane Proteins
* Large Multimeric Complexes
* Protein Assemblies

Any trajectory compatible with **MDAnalysis** can be analyzed.

---

# Citation

If you use this software in published work, please cite:

```text
Anacleto Silva de Souza, Cristiane Rodrigues Guzzo, Siewert-Jan Marrink, Mechanical Properties Analysis Toolkit for Molecular Dynamics Simulations, 2026.
https://github.com/anacletosouza/mechanical_properties
```

---

# Authors

**Anacleto Silva de Souza**

[anacletosilvadesouza@usp.br](mailto:anacletosilvadesouza@usp.br)

---

# License

MIT License - see LICENSE file for details. This tool was supported by São Paulo Research Foundation (FAPESP) 2023/18211-0 and 2025/05583-1.

---

# Units

Every quantity is computed internally in SI units, but everything written to disk or drawn in a figure is reported on the microscopic scales normally used for biomolecular systems, so that no reported value needs a power of ten:

| Quantity | Unit |
| -------- | ---- |
| Time | ns |
| Angular velocity | rad/ns |
| Angular momentum | kDa·nm²/ns |
| Rotational energy | J/mol |
| Torque | pN·nm |
| Rotational diffusion coefficient | μs⁻¹ |
| Orientational correlation time | ns |

The column names of every TSV carry the unit explicitly (`time_ns`, `L_mod_kDa_nm2_ns`, `omega_mod_rad_ns`, `E_rot_J_mol`).

`kDa`, `nm` and `ns` form one consistent system, so angular momentum, angular velocity and rotational energy are all expressed on it: $1\text{ kDa}\cdot\text{nm}^2/\text{ns} = 1.66053906660 \times 10^{-33}\text{ kg}\cdot\text{m}^2/\text{s}$. Rotational energy is reported in $\text{J/mol}$ rather than in $\text{kDa}\cdot\text{nm}^2/\text{ns}^2$ so that it can be read directly against $RT = 2577\text{ J/mol}$ at $310\text{ K}$. No quantity is normalised by $k_BT$ or by $\hbar$.

Note that the reported rotational energy is $\frac{1}{2} L\cdot\omega$ evaluated from the finite difference between consecutive frames. It therefore measures the coherent rotation over one frame interval, not the equipartition value, and for a large solvated assembly sampled every few hundred picoseconds it is expected to be orders of magnitude below $RT$.

> **Versions before 1.1.0.** Angular momentum was written in units of $\hbar$ and rotational energy in units of $k_BT$. In `v1_v2_angles.py` the per-vector quantities were moreover computed without converting ångström to metres and amu to kilograms, so the angular momentum and rotational energy in `*_timeseries.tsv` and `summary.tsv` were off from SI by a factor of about $1.7 \times 10^{-47}$ before that normalisation was applied. Angular velocity, the angles and the rotational diffusion coefficient were unaffected, because the ångström and amu factors cancel in $I^{-1}L$. Files written by an earlier version cannot be compared with files written by this one.

---

# Atom Selection

By default every rotational property is computed over the whole system contained in the trajectory (`--selection all`), glycans included.

> **Check this default against your system.** `all` means every atom the trajectory holds, which for a membrane-embedded protein includes the bilayer, and for an unstripped trajectory the solvent and ions as well. Angular momentum, rotational energy, torque and the rotational diffusion coefficient are then dominated by whatever carries most of the moment of inertia, which is usually not the molecule of interest: a $220 \times 220\text{ \AA}$ lipid patch contributes an order of magnitude more than the protein embedded in it. Pass an explicit `--selection` whenever the trajectory contains anything besides the molecule being analysed.

To restrict the analysis to the protein only, use either of:

```bash
mec-property rotation ... --protein_only
mec-property rotation ... --selection "protein"
```

Any MDAnalysis selection string is accepted, for example `--selection "protein and not resname NAG"` or `--selection "segid A"`. The selection is applied both to the angular momentum, torque and angular velocity calculations and to the rotational diffusion coefficient.

For a glycosylated protein in a lipid bilayer, name the protein and its glycan residues so that the bilayer is left out. With CHARMM carbohydrate residue names:

```bash
mec-property rotation ... \
    --selection "protein or resname BGLCNA AMAN BMAN BGAL AFUC ANE5AC AGALNA"
```

The residue names present in a given system can be listed with:

```bash
python -c "import MDAnalysis as mda, numpy as np; \
u = mda.Universe('fit_ref.tpr'); print(np.unique(u.atoms.resnames))"
```

---

# Input Files

The topology must contain the same atoms as the trajectory. For the glycoprotein-only processed trajectories (`md_center_fit.xtc`), the corresponding stripped topology is `fit_ref.tpr` (and **not** the full solvated/membrane `md.tpr` containing ~1.5 million atoms).

The rotational diffusion coefficient is estimated from the angular mean square displacement and needs a trajectory with enough incremental rotations; the minimum is set by `--min_frames` (default 20).
