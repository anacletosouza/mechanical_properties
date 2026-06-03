# Mechanical Properties Analysis Toolkit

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

**Mechanical Properties Analysis Toolkit** is a Python package designed for the automated extraction of structural, dynamical, and mechanical properties from Molecular Dynamics (MD) simulations.

The package contains examples of Spike protein (WT, Delta and Omicron) MD trajectories with time steps kept each 50 ns (from 0 to 500 ns) (2 replicates each).

The toolkit was developed for the analysis of large biomolecular systems, including:

* Viral glycoproteins
* Membrane proteins
* Multimeric protein assemblies
* Protein complexes
* Coarse-grained and atomistic simulations

Built on top of **MDAnalysis**, the package provides reproducible command-line workflows that generate publication-quality figures, statistical reports, and structural interpretations directly from MD trajectories.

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

* Rotational diffusion coefficient
* Angular velocity
* Torque calculations
* Angular momentum

## Structural Geometry

* Vector-angle analysis
* Domain orientation measurements
* Intrinsic rotational vectors

## Visualization

* Publication-ready figures
* PNG and SVG outputs
* PyMOL integration
* TSV statistical summaries

---

# Installation

Clone the repository:

```bash
git clone https://github.com/anacletosouza/mechanical_properties.git

cd mechanical_properties
```

Install in editable mode:

```bash
pip install -e .
```

Verify installation:

```bash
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

# Example System

The examples below were performed using the trimeric SARS-CoV-2 Spike glycoprotein.

## Chain Definitions

| Chain | Residues |
| ----- | -------- |
| A     | 1–1273   |
| B     | 1–1273   |
| C     | 1–1273   |

## Functional Domains

| Domain | Residues  |
| ------ | --------- |
| NTD    | 13–303    |
| RBD    | 319–541   |
| FP     | 788–806   |
| HR1    | 910–984   |
| HR2    | 1131–1162 |

---

# RMSD Analysis

## Description

Root Mean Square Deviation (RMSD) was calculated to quantify global structural deviations throughout the simulations.

The analysis was performed using two independent replicas for each Spike variant:

* WT
* Delta
* Omicron

All three protomers were analyzed simultaneously.

---

## WT

```bash
mec-property rmsd \
  --tpr_files wt_rep1_analysis/glycoprotein.tpr wt_rep2_analysis/glycoprotein.tpr \
  --xtc_files wt_rep1_analysis/md_center_fit.xtc wt_rep2_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:protomer_A=1:1273;B:protomer_B=1:1273;C:protomer_C=1:1273" \
  --start_time_ps 0 \
  --output RMSD/WT
```

## Delta

```bash
mec-property rmsd \
  --tpr_files delta_rep1_analysis/glycoprotein.tpr delta_rep2_analysis/glycoprotein.tpr \
  --xtc_files delta_rep1_analysis/md_center_fit.xtc delta_rep2_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:protomer_A=1:1273;B:protomer_B=1:1273;C:protomer_C=1:1273" \
  --start_time_ps 0 \
  --output RMSD/delta
```

## Omicron

```bash
mec-property rmsd \
  --tpr_files omicron_rep1_analysis/glycoprotein.tpr omicron_rep2_analysis/glycoprotein.tpr \
  --xtc_files omicron_rep1_analysis/md_center_fit.xtc omicron_rep2_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:protomer_A=1:1273;B:protomer_B=1:1273;C:protomer_C=1:1273" \
  --start_time_ps 0 \
  --output RMSD/omicron
```

### Generated Outputs

```text
RMSD/
├── TSV/
├── FIGURES/
├── PNG/
├── SVG/
└── report.txt
```

---

# RMSF Analysis

## Description

RMSF analysis was performed to quantify residue-level flexibility.

The following Spike domains were investigated:

* NTD (13–303)
* RBD (319–541)
* FP (788–806)
* HR1 (910–984)
* HR2 (1131–1162)

To exclude the equilibration phase, calculations started after **10 ns**.

---

## WT

```bash
mec-property rmsf \
  --tpr_files wt_rep1_analysis/glycoprotein.tpr wt_rep2_analysis/glycoprotein.tpr \
  --xtc_files wt_rep1_analysis/md_center_fit.xtc wt_rep2_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162;B:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162;C:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162" \
  --start_time_ps 10000 \
  --output RMSF/wt
```

---

# Principal Component Analysis (PCA) & Free Energy Landscape (FEL)

## Description

PCA was used to identify dominant collective motions of the Spike ectodomain.

### Analysis Parameters

| Parameter         | Value    |
| ----------------- | -------- |
| Temperature       | 310 K    |
| Bins              | 50 × 50  |
| Start time        | 10 ns    |
| Residues analyzed | 1–1140   |
| Alignment         | Cα atoms |

The first two principal components were used to construct Free Energy Landscapes (FEL).

---

## Example (Histogram-based)

```bash
mec-property pca \
  --tpr_files wt_rep1_analysis/glycoprotein.tpr \
  --xtc_files wt_rep1_analysis/md_center_fit.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A=1:1140;B=1:1140;C=1:1140" \
  --start_time_ps 10000 \
  --temperature 310 \
  --bins 50 \
  --output PCA_FEL/wt_rep1
```

### Outputs

* Principal Components
* Explained Variance
* Free Energy Landscapes
* FEL Evolution
* Free Energy Distributions

---

# PCA with Free Energy Landscape using Kernel Density Estimation (PCA-FEL-KDE)

## Description

The PCA-FEL-KDE method provides an alternative approach to construct Free Energy Landscapes using **Kernel Density Estimation (KDE)** instead of histogram binning. This approach offers several advantages:

### Advantages of KDE-based FEL:

1. **Smoother landscapes** - KDE produces continuous, differentiable free energy surfaces
2. **Reduced binning artifacts** - No arbitrary choice of bin boundaries
3. **Better sampling of sparse regions** - KDE provides non-zero probability in under-sampled areas
4. **Bandwidth optimization** - Automatic selection of optimal smoothing parameters (Scott or Silverman rules)
5. **More accurate for small datasets** - Performs better with limited sampling

### Calculation Method

The free energy is calculated using the following statistical mechanics relationship:

```
ΔG(PC₁, PC₂) = -RT·ln[ρ(PC₁, PC₂)]
```

Where:
- **ΔG**: Free energy (kcal/mol)
- **R**: Universal gas constant (0.0019872041 kcal·mol⁻¹·K⁻¹)
- **T**: Temperature (Kelvin)
- **ρ(PC₁, PC₂)**: Probability density estimated via Gaussian KDE

The probability density is estimated as:

```
ρ(x) = (1/n) Σ K(x - x_i)
```

With Gaussian kernel:

```
K(u) = (1/√(2π))·exp(-u²/2σ²)
```

### Key Parameters

| Parameter | Description | Default | Effect |
|-----------|-------------|---------|---------|
| `--bw_method` | Bandwidth method | "scott" | Controls smoothness (scott, silverman, or float) |
| `--grid_resolution` | Grid points per dimension | 200 | Resolution of the FEL surface |
| `--padding` | Padding around data | 0.0 | Extra space around the landscape |
| `--temperature` | Temperature (K) | 310 | RT factor for energy scaling |

### Examples

#### Basic KDE-based FEL Analysis

```bash
mec-property pca-fel-kde \
  --tpr_file wt_rep1_analysis/glycoprotein.tpr \
  --xtc_file wt_rep1_analysis/md_center_fit.xtc \
  --temperature 310 \
  --start_time_ps 10000 \
  --output PCA_FEL_KDE/wt_rep1
```

#### Advanced Analysis with Custom Parameters

```bash
mec-property pca-fel-kde \
  --tpr_file delta_rep1_analysis/glycoprotein.tpr \
  --xtc_file delta_rep1_analysis/md_center_fit.xtc \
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

#### Customizing Figure Appearance

```bash
mec-property pca-fel-kde \
  --tpr_file omicron_rep1_analysis/glycoprotein.tpr \
  --xtc_file omicron_rep1_analysis/md_center_fit.xtc \
  --font_size 14 \
  --cmap viridis \
  --levels 100 \
  --figsize 10 8 \
  --title "Omicron Spike FEL (KDE)" \
  --show_temperature_in_title \
  --output PCA_FEL_KDE/omicron_rep1
```

#### Comparison with Histogram-based Method

```bash
# Histogram-based (traditional)
mec-property pca \
  --tpr_files variant.tpr \
  --xtc_files variant.xtc \
  --input_len_chain "fix=A:1273,B:1273,C:1273" \
  --residue_selection "A=1:1140;B=1:1140;C=1:1140" \
  --start_time_ps 10000 \
  --bins 50 \
  --output PCA_FEL/histogram

# KDE-based (smoother)
mec-property pca-fel-kde \
  --tpr_file variant.tpr \
  --xtc_file variant.xtc \
  --start_time_ps 10000 \
  --bw_method scott \
  --grid_resolution 200 \
  --output PCA_FEL_KDE/kde
```

### Understanding Bandwidth Selection

The bandwidth parameter critically affects the FEL smoothness:

```bash
# Scott's rule (default) - Good for most systems
--bw_method scott

# Silverman's rule - Slightly smoother
--bw_method silverman

# Manual bandwidth (0.5) - More detailed, potentially noisier
--bw_method 0.5

# Manual bandwidth (2.0) - Very smooth, global features only
--bw_method 2.0
```

### Output Files

```text
PCA_FEL_KDE/wt_rep1/
├── pca_scores.tsv              # PCA scores over time
├── explained_variance.tsv      # Variance explained by each PC
├── mean_coordinates.npy        # Mean coordinates for reconstruction
├── fel_grid_data.tsv           # FEL values on grid (if --save_grid)
├── fel_point_data.tsv          # FEL values at trajectory points (if --save_points)
├── FEL_temporal_direction.png  # FEL plot (PNG, high resolution)
└── FEL_temporal_direction.svg  # FEL plot (SVG, vector format)
```

### Temporal Analysis Features

The KDE-based method includes temporal visualization options:

```bash
mec-property pca-fel-kde \
  --tpr_file variant.tpr \
  --xtc_file variant.xtc \
  --time_chosen_ns 30 100 300 450 \
  --num_arrows 50 \
  --show_arrows \
  --show_markers \
  --start_label "Initial (10 ns)" \
  --end_label "Final (500 ns)" \
  --output PCA_FEL_KDE/temporal_analysis
```

This generates:
- **Temporal arrows** showing the direction of conformational evolution
- **Time markers** with annotations at specified frames
- **Start/end points** clearly labeled on the landscape

---

# Vector Angle Analysis

## Structural Vectors

| Vector | Residues  |
| ------ | --------- |
| vTM    | 1214–1254 |
| v1     | 1172–1202 |
| v2     | 1144–1158 |
| v3     | 14–1138   |

## Angular Metrics

```text
θ1 = angle(vTM , v1)

θ2 = angle(v1 , v2)

θ3 = angle(v2 , v3)
```

Using the complement convention:

```text
θ = 180° − θ
```

---

## Example

```bash
mec-property angle \
  --tpr_files wt_rep1_analysis/glycoprotein.tpr wt_rep2_analysis/glycoprotein.tpr \
  --xtc_files wt_rep1_analysis/md_center_fit.xtc wt_rep2_analysis/md_center_fit.xtc \
  --time_start_ps 0 \
  --time_end_ps 500000 \
  --chains_vector_v1 "A:1214:1254,B:1214:1254,C:1214:1254" \
  --chains_vector_v2 "A:1172:1202,B:1172:1202,C:1172:1202" \
  --pivot_v1 "C:1254" \
  --pivot_v2 "C:1202" \
  --complement_theta \
  --output_dir ANGLES/WT/theta1_vTM_v1
```

---

# Rotational Dynamics

## Description

Rotational properties were calculated using the full glycoprotein structure, including glycans.

The analysis provides:

* Angular Momentum
* Angular Velocity
* Rotational Kinetic Energy
* Torque
* Precession Angle
* Rotational Diffusion Coefficient (Drot)

---

## Example

```bash
mec-property rotation \
  --tpr_files wt_rep1_analysis/glycoprotein.tpr wt_rep2_analysis/glycoprotein.tpr \
  --xtc_files wt_rep1_analysis/md_center_fit.xtc wt_rep2_analysis/md_center_fit.xtc \
  --start_time_ps 10000 \
  --end_time_ps 500000 \
  --df_rot 1 \
  --output_dir full_sequence_rotational/WT
```

---

# Output Structure

```text
analysis_output/
│
├── TSV/
│   ├── results.tsv
│   └── statistics.tsv
│
├── FIGURES/
│   ├── figure1.png
│   ├── figure1.svg
│   └── ...
│
├── PICKLE/
│
├── PYMOL/
│
└── report.txt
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
Anacleto Silva de Souza
Cristiane Rodrigues Guzzo
Siewert-Jan Marrink

Mechanical Properties Analysis Toolkit for Molecular Dynamics Simulations

https://github.com/anacletosouza/mechanical_properties
```

---

# Authors

**Anacleto Silva de Souza**
University of São Paulo (USP) and University of Groningen (UG)

**Cristiane Rodrigues Guzzo**
University of São Paulo (USP)

**Siewert-Jan Marrink**
University of Groningen (UG)

[anacletosilvadesouza@usp.br](mailto:anacletosilvadesouza@usp.br)

---

# License

MIT License

---

<div align="center">

### If this project helps your research, consider starring the repository.
</div>
