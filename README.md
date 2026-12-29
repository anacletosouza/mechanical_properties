# Mec_Property: Mechanical Properties Analysis Toolkit for molecular dynamics analysis

<div align="center">

![Python](https://img.shields.io/badge/Python-3.10+-blue.svg)
![MDAnalysis](https://img.shields.io/badge/MDAnalysis-Compatible-green.svg)
![GROMACS](https://img.shields.io/badge/GROMACS-Supported-orange.svg)
![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)
![Status](https://img.shields.io/badge/Status-Active-success.svg)

### Structural, Dynamical and Mechanical Analysis of Molecular Dynamics Simulations

*Automated workflows for RMSD, RMSF, DCCM, PCA/FEL, Rotational Dynamics and Vector-Based Structural Analyzes*

</div>

---

# Overview

**Mechanical Properties Analysis Toolkit** (`mec-property` v1.2.0+) is a Python package designed for the automated extraction of structural, dynamical, and mechanical properties from Molecular Dynamics (MD) simulations.

The package was developed for, and is demonstrated on, MD trajectories of the SARS-CoV-2 Spike glycoprotein (WT, Delta and Omicron) from 0 to 500 ns, **4 independent replicas** each. The trajectories themselves are not distributed with the code: they are deposited at Zenodo under DOI [10.5281/zenodo.20379415](https://doi.org/10.5281/zenodo.20379415), and every command below is written against that layout.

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

# What the output looks like

Every figure below was produced by the commands of this README on the trimeric SARS-CoV-2 Spike
glycoprotein in a lipid membrane: four independent all-atom replicas (CHARMM36, 500 ns each) and
two coarse-grained replicas (Martini 3, 500 ns each, mapped with `auto_mart3`). Figures are written
as PNG and SVG; the numbers behind each one are in the `TSV/` folder of the same run.

## All-atom and coarse-grained systems

The toolkit reads one backbone site per residue. It finds that site in the structure: `CA` in an
all-atom model, `BB` in a Martini coarse-grained model, and `--backbone_name` overrides it. Every
analysis — RMSD, RMSF, DCCM, PCA, FEL, vector angles, rotational properties — therefore runs on
either kind of model with the same command line.

Chains are another difference between the two. An all-atom model built chain by chain writes each
protein chain followed by its glycans, and the chains can be read from that order. A coarse-grained
model usually writes every protein chain as one block and all the glycans after it, so that order
separates nothing. Give `--chain_lengths` there:

```bash
--chain_lengths "A:1273,B:1273,C:1273"     # a homotrimer
--chain_lengths "A:214,B:214,C:447"        # chains of different lengths are the point of the option
```

The lengths are protein residues per chain, in the order of the structure, and they are read as
given: nothing assumes that the chains of a complex are equal, so a heteromultimer is written out
chain by chain. A chain that a selection names and the structure does not hold now stops the run
with a message; before, such a selection silently produced a degenerate vector and an angle of
exactly 180°.

## Backbone RMSD

`mec-property rmsd` fits each frame on the first and reports the RMSD of the whole trimer and of
every domain of every chain. The domains are given per chain, so a heteromultimer is written out
chain by chain.

![RMSD of the trimer and of each domain](docs/figures/mec_rmsd_aa_cg.png)

```bash
mec-property rmsd --tpr_files cg_rep1_spike.gro --xtc_files cg_rep1_spike.xtc \
    --input_len_chain "A:1273,B:1273,C:1273" \
    --residue_selection "A:NTD=13:303,RBD=319:541,S2=686:1138;B:NTD=13:303,RBD=319:541,S2=686:1138;C:NTD=13:303,RBD=319:541,S2=686:1138" \
    --backbone_name BB --output rmsd_cg
```

(a) the trimer over 500 ns; (b) the mean per domain over the three protomers, the bar being the
mean over time and chains and the whisker its standard deviation. The coarse-grained model drifts
less from its starting structure than the all-atom one does, most of all in the NTD: a Martini
backbone with its elastic terms has fewer ways to deform than an atomistic one.

## Per-residue RMSF

`mec-property rmsf` gives the fluctuation of every residue around its mean position, per chain and
per domain.

![RMSF per residue](docs/figures/mec_rmsf_aa_cg.png)

```bash
mec-property rmsf --tpr_files cg_rep1_spike.gro --xtc_files cg_rep1_spike.xtc \
    --residue_selection "A:NTD=13:303,RBD=319:541,S2=686:1138;B:NTD=13:303,RBD=319:541,S2=686:1138;C:NTD=13:303,RBD=319:541,S2=686:1138" \
    --backbone_name BB --output rmsf_cg
```

The line is the mean over the three protomers and the band the spread between them. The two models
place the flexible loops at the same residues and differ mostly in height, the coarse-grained model
being the quieter of the two by a few tenths of an ångström.

## Rotational diffusion

`mec-property rotation` integrates the frame-to-frame rotation of the backbone sites, builds the
angular MSD and fits ⟨θ²⟩ = 2·D·t through the origin (1 rotational degree of freedom here).

| all-atom (CHARMM36) | coarse-grained (Martini 3) |
|---|---|
| ![](docs/figures/rot_diffusion_aa.png) | ![](docs/figures/rot_diffusion_cg.png) |

The two models agree on the rotational diffusion of the trimer to within the spread of the
replicas (4 %). They differ in how well the straight line describes the data: the all-atom angular
MSD is linear from the first lag, while the coarse-grained one rises steeply over the first
nanoseconds and then follows a smaller slope, which a line through the origin cannot follow — hence
R² ≈ 0.4. Read the coarse-grained D_rot as an estimate over the fitted window, and compare models
only through the same fit. The numbers are in the summary table further down.

## Angular distributions

`mec-property angle` builds two vectors from residue ranges, each about its own pivot, and follows
the angle between them along the trajectory, with its angular velocity, angular momentum, torque
and rotational energy.

The four hinge angles of the SARS-CoV-2 Spike stalk, over 500 ns: the four all-atom replicas
pooled (black) against the two Martini 3 replicas optimized with `auto_mart3` (blue).

![hinge angles of the Spike, all-atom and coarse-grained](docs/figures/spike_hinge_angles_AA_CG.png)

Per replica, the same four angles:

| | all-atom (CHARMM36) | coarse-grained (Martini 3) |
|---|---|---|
| θ₂ (v1, v2) | ![](docs/figures/angle_theta2_aa.png) | ![](docs/figures/angle_theta2_cg.png) |
| tilt (vTM, v3) | ![](docs/figures/angle_tilt_aa.png) | ![](docs/figures/angle_tilt_cg.png) |

The four hinge angles of the coarse-grained trimer fall inside the spread of the all-atom
replicas. The distributions of the individual replicas are broad and differ from one another in
both models, which is what the spread of the means reflects: four replicas of 500 ns do not
converge these angles.

## Conformational change on the free-energy landscape

`mec-property pca-fel-kde` projects the backbone sites onto their first two principal components and
turns the density of the projection into a free energy. The animation shows both halves of that
calculation at once, beside a third panel from `mec-property angle`: the structure at a given frame,
the marker that the same frame occupies on the landscape of its own simulation, and the angle
between each pair of domains up to that frame.

![free-energy landscape of each model](docs/figures/mec_fel_aa_cg.png)

```bash
mec-property pca-fel-kde --tpr_file cg_rep1_spike.gro --xtc_file cg_rep1_spike.xtc \
    --temperature 310 --align --output fel_cg
```

The white line is the path of the trajectory over the surface. The same calculation drives the
animation below, frame by frame:

![the Spike moving on its free-energy landscape](docs/figures/spike_fel_animation.gif)

Replica 1 of each model over 500 ns: one rendered frame every 5 ns against scores written every
1 ns, so the structure and the marker are the same instant. The white trail is the path already
walked, the open circle the start. In the right-hand panel the solid part of each curve is the
time already played and the dot is the current value. Full resolution, 1920 x 1094:
[docs/videos/spike_fel_animation.mp4](docs/videos/spike_fel_animation.mp4).

```bash
mec-property pca-fel-kde --tpr_file cg_rep1_spike.gro --xtc_file cg_rep1_spike.xtc \
    --temperature 310 --align --save_grid --save_points --output fel_cg
```

Each landscape comes from its own PCA, so PC1 and PC2 are not the same axes in the two rows: what
compares between models is the shape of the path within each landscape, not a position in it. The
colour scale is shared by both rows and capped at 6 kcal mol⁻¹. `--save_grid` and `--save_points`
write the contoured surface and the per-frame scores as TSV, which is what the animation reads.

---

## All-atom against coarse-grained, side by side

Four all-atom replicas (CHARMM36) and two optimized coarse-grained replicas (Martini 3),
500 ns each. Each entry is the mean over replicas ± the standard error of that mean; RMSD and
RMSF are averaged over time and over the three protomers inside each replica, the angles over
time. The last column is coarse-grained minus all-atom.

| quantity | all-atom (n = 4) | coarse-grained (n = 2) | difference |
|---|---|---|---|
| RMSD, whole trimer (Å) | 3.26 ± 0.08 | 1.93 ± 0.08 | −1.33 |
| RMSD, NTD (Å) | 3.23 ± 0.07 | 1.30 ± 0.01 | −1.93 |
| RMSD, RBD (Å) | 1.69 ± 0.08 | 1.38 ± 0.04 | −0.32 |
| RMSD, S2 (Å) | 2.18 ± 0.05 | 1.42 ± 0.03 | −0.76 |
| RMSF, NTD (Å) | 4.74 ± 0.27 | 3.96 ± 0.77 | −0.78 |
| RMSF, RBD (Å) | 4.31 ± 0.20 | 3.75 ± 0.78 | −0.56 |
| RMSF, S2 (Å) | 4.82 ± 0.23 | 4.30 ± 0.86 | −0.52 |
| θ₁ (vTM, v1) | 124.6 ± 7.9° | 112.6 ± 0.6° | −11.9° |
| θ₂ (v1, v2) | 121.0 ± 7.1° | 125.3 ± 7.1° | +4.3° |
| θ₃ (v2, v3) | 140.5 ± 4.7° | 139.1 ± 6.5° | −1.4° |
| tilt (vTM, v3) | 124.9 ± 3.0° | 121.1 ± 7.8° | −3.8° |
| *D*<sub>rot</sub> (µs⁻¹) | 3.32 ± 0.17 | 3.20 ± 0.03 | −0.12 |
| τ<sub>c</sub> (ns) | 152 ± 8 | 156 ± 1 | +4 |

The coarse-grained model is the stiffer of the two: it drifts 1.3 Å less from its starting
structure over the trimer and 1.9 Å less in the NTD, and every residue fluctuates about half an
ångström less. The rotational diffusion of the trimer agrees to 4 %. Of the four hinge angles,
three agree within the spread of the replicas; θ₁ is 12° smaller in the coarse-grained model,
the largest single disagreement between them. Four and two replicas of 500 ns do not converge
these angles, so read the ± as the spread between replicas and not as a converged error.
Everything here comes from `mec-property` on the trajectories of this work.

**Equilibrium, and what the offset between the two RMSD curves means.** Every domain reaches a
plateau inside the first 100 ns and stays on it: after that the per-domain RMSD drifts by
0.03–0.12 Å per 100 ns in the all-atom replicas and by 0.01–0.04 Å per 100 ns in the coarse-grained
ones, a tenth of the difference between the models. The two curves of panel (a) are therefore
separated by a constant offset rather than by a trend, and that offset is a structural one: the
domains sit and move differently with respect to one another in the two models — a collective
rearrangement, which the whole-trimer RMSD measures and the hinge angles show directly. Inside the
domains the two models behave alike. The RMSF differs by 0.5–0.8 Å, within the combined error of
the replicas in all three domains, and the per-residue profiles track each other closely (Pearson
r = 0.98 for the NTD and 0.99 for the RBD and S2): the same residues are flexible, to the same
degree, in both representations. One caveat on the collective side: the hinge angles of the
individual replicas wander over the run — up to 17° per 100 ns for θ₂ of one all-atom replica —
so the arrangement of the domains relative to one another is sampled, not converged, in either
model.


Every hinge angle of the coarse-grained model sits within one standard deviation of its all-atom
counterpart, and the two agree on the rotational diffusion of the trimer to about 11 %. What
differs is the width of the distributions: the coarse-grained angles fluctuate about half as much,
the same stiffness that the RMSD rows show. Two runs of 500 ns do not converge these angles, so
read the spread as the sampling of one replica, not as an error on the mean.

---

# Installation

Clone the repository:

```bash
git clone https://github.com/anacletosouza/mechanical_properties.git

cd mechanical_properties
```

Install the dependencies and the package in editable mode (requires version `1.2.0` or later):

```bash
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

Root Mean Square Fluctuation (RMSF) and Dynamic Cross-Correlation Matrix (DCCM) analyzes were performed from `0` to `500 ns` across the functional domains:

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

# Data

The trajectories analyzed with this package are deposited at Zenodo:

**DOI [10.5281/zenodo.20379415](https://doi.org/10.5281/zenodo.20379415)**

The deposit holds, for each of WT, Delta and Omicron, four independent 500 ns replicas as
`<variant>/<variant>_rep<n>_analysis/`, each with the reference topology `fit_ref.tpr` and the
trajectory `md_center_fit.xtc` used by every command above.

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

**Cristiane Rodrigues Guzzo**

[crisguzzo@usp.br](mailto:crisguzzo@usp.br)

**Siewert-Jan Marrink**

[s.j.marrink@rug.nl](mailto:s.j.marrink@rug.nl)

---

# License

Apache License 2.0 — see [LICENSE](LICENSE) and [NOTICE](NOTICE).

Copyright 2026 Anacleto Silva de Souza, Cristiane R. Guzzo, Siewert J. Marrink and the
University of Groningen. This is the licence of the companion packages `auto_mart3` and
`cg_martini3` and the one the Martini ecosystem converged on; it also carries an explicit
patent grant, which a bare MIT licence does not.

This work was supported by the São Paulo Research Foundation (FAPESP), process numbers
2025/05583-1 and 2023/18211-0.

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

`kDa`, `nm` and `ns` form one consistent system, so angular momentum, angular velocity and rotational energy are all expressed on it: $1\text{ kDa}\cdot\text{nm}^2/\text{ns} = 1.66053906660 \times 10^{-33}\text{ kg}\cdot\text{m}^2/\text{s}$. Rotational energy is reported in $\text{J/mol}$ rather than in $\text{kDa}\cdot\text{nm}^2/\text{ns}^2$ so that it can be read directly against $RT = 2577\text{ J/mol}$ at $310\text{ K}$.

Note that the reported rotational energy is $\frac{1}{2} L\cdot\omega$ evaluated from the finite difference between consecutive frames. It therefore measures the coherent rotation over one frame interval, not the equipartition value, and for a large solvated assembly sampled every few hundred picoseconds it is expected to be orders of magnitude below $RT$.

---

# Atom Selection

By default every rotational property is computed over the whole system contained in the trajectory (`--selection all`), glycans included.

> **Check this default against your system.** `all` means every atom the trajectory holds, which for a membrane-embedded protein includes the bilayer, and for an unstripped trajectory the solvent and ions as well. Angular momentum, rotational energy, torque and the rotational diffusion coefficient are then dominated by whatever carries most of the moment of inertia, which is usually not the molecule of interest: an area lipid patch contributes an order of magnitude more than the protein embedded in it. Pass an explicit `--selection` whenever the trajectory contains anything besides the molecule being analyzed.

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

## Structure building

Three commands that build a homolog's system from a reference that is
already parameterized. They are meant to be run in order, but each stands
alone.

```
glycotransfer   reference topology + coordinates + target PDB
                        -> target topology + coordinates
disulfides      topology + coordinates  -> report, or patched topology
swap-homolog    assembled system + target  -> target in that system
```

A worked example, with data, is in `mechanical_properties/examples/` (`spike_demo/`: reduced all-atom and coarse-grained trajectories of the Spike).

### `mec-property glycotransfer`

Transfers atom types, charges, bonds, impropers, CMAP terms, position
restraints, glycan ring restraints, disulfides, terminal and glycosylation
patches, and the glycans themselves, from a parameterized reference onto a
homolog given as a protein-only PDB. Angles, 1-4 pairs and proper dihedrals
are rebuilt from the resulting bond graph. Glycosylation sites are matched by
sequence alignment, so the two constructs may be numbered differently.

```bash
mec-property glycotransfer --ref-itp PRO?.itp --ref-coords ref.gro \
                           --target-pdb target.pdb --map A=PROA B=PROB C=PROC \
                           --out-dir built
```

`--self-test` rebuilds the reference from itself and compares every term; use
it when you change reference.

### `mec-property swap-homolog`

Replaces the solute of an assembled system -- in a membrane, in solvent, or
both -- with a homolog, keeping everything around it.

```bash
mec-property swap-homolog --system solv_ions.gro --target built/target_glycosylated.gro \
                          --ref-top ref/PRO?.itp --target-top built/toppar/PRO?.itp \
                          --output system_swapped.gro --aligned-target aligned.gro
```

What makes it general:

* **The solute is whatever the topologies cover.** With `--ref-top` the solute
  is read from the moleculetypes and matched atom for atom, so a covalently
  bound lipid, a cofactor or a glycan is part of it without being named.
  Without a topology the target file's own residue names define it.
* **Residues are paired by sequence alignment**, never by residue number. Two
  constructs numbered differently, or differing in length, align correctly.
  The per-chain identity is printed; a value under 30% is flagged, and an
  overall RMSD above 0.5 nm draws a note, because both usually mean the chains
  do not correspond rather than that the homologs differ.
* **`--transfer`** chooses what comes across from the reference: any of
  `membrane`, `solvent`, `ions`, or `all`/`none`. Default is all three.
* **Transmembrane residues are upweighted** in the fit (`--tm-weight`, default
  10), because they set the register in the bilayer. The bilayer is found from
  the lipid head-group atom (`--bilayer-atom`, default `P`). For a soluble
  system pass `--tm-weight 1`.
* **The box is copied verbatim**, all nine fields, so triclinic and hexagonal
  cells survive. A PDB `CRYST1` record is converted.
* Clashing lipids, waters and ions are deleted whole residue at a time
  (`--cutoff`), and the net charge is restored with ions. Charges come from
  the topology when given; otherwise from a formal-charge table, which the run
  checks against the reference and warns about if it does not come out neutral.

`--aligned-target` writes the superposed homolog alone, with the reference
box, which is the quickest way to check placement in VMD:

```tcl
mol new solv_ions.gro
mol new target_aligned.gro
pbc box -mol 0
pbc wrap -compound res -center com -centersel "not water and not ions" -all
```

### `mec-property disulfides`

A CHARMM-GUI topology records cysteines as the builder left them. If the
reference was built with every cysteine free, every structure derived from it
inherits free cysteines even where two SG atoms sit at bonding distance.

```bash
mec-property disulfides --top toppar/PRO?.itp --coords target_glycosylated.gro
```

reports the SG-SG pairs within `--cutoff` (default 0.25 nm) that carry no bond.
**Nothing is written without `--apply`**, because adding a bridge changes the
chemistry and the point of a transfer is usually to preserve the reference's
characteristics.

With `--apply` each bridge costs both thiol hydrogens; the cystine types and
charges are copied from a topology that already has one (`--template-top`),
and angles, 1-4 pairs and proper dihedrals are rebuilt from the bond graph and
diffed against the originals. With no template available the run stops rather
than inventing parameters. Atom counts change, so the coordinate file has to
lose the same hydrogens before `grompp`.
