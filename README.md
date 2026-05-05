# Mechanical Properties Analysis Toolkit

A comprehensive Python toolkit for analyzing mechanical properties from Molecular Dynamics (MD) simulations, with special support for multimeric protein systems.

## Features

- **RMSD Analysis**: Root Mean Square Deviation with per-chain and per-domain support
- **RMSF Analysis**: Per-residue fluctuations with domain-level aggregation
- **DCCM**: Distance-based Dynamic Cross-Correlation Matrix with PyMOL visualization
- **PCA/FEL**: Principal Component Analysis with Free Energy Landscape projection
- **Rotational Properties**: Angular momentum, torque, and rotational diffusion coefficients
- **Vector Angle Analysis**: Time-resolved angle calculations between defined vectors

## Installation

### From source
```bash
git clone https://github.com/anacletosouza/mechanical_properties.git
cd mechanical_properties
pip install -e .
```

### Dependencies
- MDAnalysis >= 2.0.0
- numpy >= 1.19.0
- pandas >= 1.2.0
- matplotlib >= 3.3.0
- scikit-learn >= 0.24.0
- scipy >= 1.6.0
- statsmodels >= 0.12.0
- tqdm >= 4.50.0

Optional:
- PyMOL (for DCCM visualization)

## Quick Start

### RMSD Analysis
```bash
mec-property rmsd \
    --tpr_files sim.tpr \
    --xtc_files sim.xtc \
    --input_len_chain "fix=A:1273,B:1273,C:1273" \
    --residue_selection "A:RBD=319:541,NTD=13:303;B:FP=788:806,HR1=910:984" \
    --start_time_ps 10000 \
    --output rmsd_results
```

### DCCM with PyMOL Visualization
```bash
mec-property dccm \
    --tpr_files sim.tpr \
    --xtc_files sim.xtc \
    --input_len_chain "fix=A:1273,B:1273,C:1273" \
    --start_number_res "fix=A:1,B:34,C:1" \
    --residue_selection "A:RBD=319:541,NTD=13:303" \
    --start_time_ps 10000 \
    --top_projected_corr_max 100 \
    --select_corr_only \
    --output correlation_results
```

### PCA with Free Energy Landscape
```bash
mec-property pca \
    --tpr_files sim.tpr \
    --xtc_files sim.xtc \
    --input_len_chain "fix=A:1273,B:1273,C:1273" \
    --residue_selection "A:RBD=319:541,NTD=13:303" \
    --start_time_ps 10000 \
    --temperature 310 \
    --output pca_results
```

### Rotational Properties Analysis
```bash
mec-property rotation \
    --tpr_files sim.tpr \
    --xtc_files sim.xtc \
    --start_time_ps 10000 \
    --end_time_ps 500000 \
    --output_dir rotational_results
```

## Input Format Support

All scripts handle **linearized topologies** where:
- Multiple chains are concatenated into a single segment
- Residue numbering is continuous (e.g., 1-4223 for trimeric spike)
- Chain IDs are NOT encoded in the structure

Required inputs:
- `--input_len_chain`: Chain lengths (e.g., "fix=A:1273,B:1273,C:1273")
- `--residue_selection`: Per-chain domains (e.g., "A:RBD=319:541,NTD=13:303")
- `--start_number_res`: Starting residue numbers for PyMOL (e.g., "fix=A:1,B:34,C:1")

## Output Structure

Each analysis creates:
```
output_directory/
├── TSV/           # Tab-separated value files with numerical results
├── FIGURES/       # Publication-ready plots (PNG and SVG)
├── PICKLE/        # Serialized Python objects for reloading
├── PYMOL/         # PyMOL sessions and visualization files (if applicable)
└── report.txt     # Summary statistics and analysis report
```

## Citation

If you use this toolkit in your research, please cite:

```
Anacleto Silva de Souza. Mechanical Properties Analysis Toolkit for MD Simulations. 
GitHub Repository. https://github.com/anacletosouza/mechanical_properties
```

## License

MIT License - See LICENSE file for details.

## Author

**Anacleto Silva de Souza** - anacletosilvadesouza@usp.br

## Contributing

Issues and pull requests are welcome! Please ensure your code follows PEP 8 and includes appropriate documentation.
```
