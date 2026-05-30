# Mechanical Properties Analysis Toolkit

A Python toolkit for extracting structural, dynamical, and mechanical properties from Molecular Dynamics (MD) simulations of proteins and biomolecular complexes.

Designed for large multimeric systems such as viral glycoproteins, membrane proteins, and protein assemblies, the toolkit provides automated workflows for RMSD, RMSF, DCCM, PCA/FEL, rotational dynamics, and vector-angle analyses.

---

## This toolkit to analyze MD trajectory

Most MD analysis tools require extensive scripting and manual post-processing. This package provides:

--Support for multimeric proteins with linearized residue numbering

--Domain-level and chain-level analyses

--Figures (PNG and SVG)

--Statistical summaries in TSV format

--Automated Free Energy Landscape generation

--PyMOL integration for structural visualization

--Command-line interface with reproducible workflows

---

# Installation

Clone the repository and install in editable mode:

```bash
git clone https://github.com/anacletosouza/mechanical_properties.git

cd mechanical_properties

pip install -e .
```

Verify installation:

```bash
mec-property --help
```

---

# Typical Workflow

A common workflow for analyzing a trimeric SARS-CoV-2 Spike glycoprotein is:

```text
Trajectory
     ↓
Alignment
     ↓
RMSD
     ↓
RMSF
     ↓
DCCM
     ↓
PCA/FEL
     ↓
Structural Interpretation
```

---

# Example System

The examples below assume a trimeric Spike glycoprotein:

| Chain | Length |
| ----- | ------ |
| A     | 1273   |
| B     | 1273   |
| C     | 1273   |

Domain definitions:

| Domain | Residues  |
| ------ | --------- |
| NTD    | 13–303    |
| RBD    | 319–541   |
| FP     | 788–806   |
| HR1    | 910–984   |
| HR2    | 1131–1162 |

---

# RMSD Analysis

Calculate structural deviation during the simulation.

```bash
mec-property rmsd \
--tpr_files wt_rep1_analysis/glycoprotein.tpr \
--xtc_files wt_rep1_analysis/md_center_fit.xtc \
--input_len_chain "fix=A:1273,B:1273,C:1273" \
--residue_selection "A:RBD=319:541,NTD=13:303;B:RBD=319:541,NTD=13:303;C:RBD=319:541,NTD=13:303" \
--start_time_ps 10000 \
--output RMSD/wt
```

Generated outputs:

```text
RMSD/
├── TSV/
├── FIGURES/
└── report.txt
```

---

# RMSF Analysis

Measure residue flexibility throughout the simulation.

```bash
mec-property rmsf \
--tpr_files wt_rep1_analysis/glycoprotein.tpr wt_rep2_analysis/glycoprotein.tpr \
--xtc_files wt_rep1_analysis/md_center_fit.xtc wt_rep2_analysis/md_center_fit.xtc \
--input_len_chain "fix=A:1273,B:1273,C:1273" \
--residue_selection "A:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162;B:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162;C:RBD=319:541,NTD=13:303,FP=788:806,HR1=910:984,HR2=1131:1162" \
--start_time_ps 10000 \
--output RMSF/wt
```

Outputs include:

* Per-residue RMSF
* Per-domain RMSF
* Per-chain RMSF
* Publication-ready plots

---

# Dynamic Cross-Correlation Matrix (DCCM)

Evaluate correlated motions between residues.

```bash
mec-property dccm \
--tpr_files wt_rep1_analysis/glycoprotein.tpr \
--xtc_files wt_rep1_analysis/md_center_fit.xtc \
--input_len_chain "fix=A:1273,B:1273,C:1273" \
--start_number_res "fix=A:1,B:1,C:1" \
--residue_selection "A:RBD=319:541,NTD=13:303" \
--start_time_ps 10000 \
--output DCCM/wt
```

Produces:

* Correlation matrices
* Heatmaps
* PyMOL sessions
* Structural projections of correlated residues

---

# Principal Component Analysis (PCA)

Identify dominant collective motions and construct Free Energy Landscapes.

```bash
mec-property pca \
--tpr_files wt_rep1_analysis/glycoprotein.tpr \
--xtc_files wt_rep1_analysis/md_center_fit.xtc \
--input_len_chain "fix=A:1273,B:1273,C:1273" \
--residue_selection "A=1:1140;B=1:1140;C=1:1140" \
--start_time_ps 10000 \
--temperature 310 \
--bins 50 \
--output PCA_FEL/wt
```

Generated outputs:

* PCA projections
* Explained variance tables
* Free Energy Landscapes
* FEL vs simulation time
* Energy histograms

---

# Rotational Dynamics

Analyze rotational diffusion and angular motion.

```bash
mec-property rotation \
--tpr_files wt_rep1_analysis/glycoprotein.tpr \
--xtc_files wt_rep1_analysis/md_center_fit.xtc \
--start_time_ps 10000 \
--end_time_ps 500000 \
--output_dir ROTATION/wt
```

Outputs include:

* Angular velocity
* Angular momentum
* Torque
* Rotational diffusion coefficient

---

# Expected Output Structure

```text
analysis_output/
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

The toolkit was originally developed and tested for:

* SARS-CoV-2 Spike glycoprotein
* Viral envelope proteins
* Trimeric membrane proteins
* Large protein assemblies

but can be applied to any MD trajectory compatible with MDAnalysis.

---

# Citation

If you use this software in published work, please cite:

```text
Anacleto Silva de Souza, Cristiane Rodrigues Guzzo and Siewert-Jan Marrink

Mechanical Properties Analysis Toolkit for Molecular Dynamics Simulations.
https://github.com/anacletosouza/mechanical_properties
```

---

# Authors

Anacleto Silva de Souza, Cristiane Rodrigues Guzzo and Siewert-Jan Marrink

University of São Paulo (USP) & University of Groningen (UG)

[anacletosilvadesouza@usp.br](mailto:anacletosilvadesouza@usp.br)

---

# License

MIT License

```
```

