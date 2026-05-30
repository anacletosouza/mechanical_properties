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
* Free Energy Landscape (FEL)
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

## Example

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

