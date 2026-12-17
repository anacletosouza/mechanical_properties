#!/usr/bin/env python3
"""
Mechanical Properties Analysis Toolkit for Molecular Dynamics Trajectories

A comprehensive set of tools for analyzing mechanical properties from MD simulations:
- RMSD/RMSF analysis
- PCA with Free Energy Landscapes (FEL)
- Dynamic Cross-Correlation Matrices (DCCM)
- Rotational properties (angular momentum, torque, diffusion)
- Vector angle calculations
- PCA-FEL-KDE (Principal Component Analysis with Kernel Density Estimation)

Author: Anacleto Silva de Souza
License: MIT
"""

import argparse
import subprocess
import sys
import os
from pathlib import Path

def get_package_dir():
    """Get the package installation directory."""
    return Path(__file__).parent

def get_script_path(script_name):
    """Get the full path to a script in the package."""
    package_dir = get_package_dir()
    
    # Try scripts directory first
    script_path = package_dir / "scripts" / script_name
    if script_path.exists():
        return str(script_path)
    
    # Try with .py extension
    script_path = package_dir / "scripts" / f"{script_name}.py"
    if script_path.exists():
        return str(script_path)
    
    # Try bin directory
    script_path = package_dir / "bin" / script_name
    if script_path.exists():
        return str(script_path)
    
    raise FileNotFoundError(f"Script not found: {script_name}")

def run_script(script_name, args):
    """Run a script with the given arguments."""
    script_path = get_script_path(script_name)
    
    # Build command
    cmd = [sys.executable, script_path] + args
    
    # Run
    return subprocess.run(cmd)

def print_pca_fel_kde_help():
    """Print help for pca-fel-kde command."""
    help_text = """
usage: mec-property pca-fel-kde [-h] --tpr_file TPR_FILE --xtc_file XTC_FILE
                                [--temperature TEMPERATURE]
                                [--align] [--n_components N_COMPONENTS]
                                [--start_time_ps START_TIME_PS]
                                [--end_time_ps END_TIME_PS]
                                [--time_chosen_ns TIME_CHOSEN_NS [TIME_CHOSEN_NS ...]]
                                [--time_chosen_ps TIME_CHOSEN_PS [TIME_CHOSEN_PS ...]]
                                [--xmin XMIN] [--xmax XMAX] [--ymin YMIN] [--ymax YMAX]
                                [--bw_method BW_METHOD]
                                [--grid_resolution GRID_RESOLUTION]
                                [--padding PADDING] [--epsilon EPSILON]
                                [--figsize FIGSIZE FIGSIZE]
                                [--font_size FONT_SIZE] [--dpi DPI]
                                [--transparent] [--cmap CMAP] [--levels LEVELS]
                                [--cbar_label CBAR_LABEL] [--xlabel XLABEL] [--ylabel YLABEL]
                                [--show_variance] [--title TITLE]
                                [--show_temperature_in_title] [--show_arrows]
                                [--num_arrows NUM_ARROWS] [--arrow_length ARROW_LENGTH]
                                [--arrow_color ARROW_COLOR] [--arrow_alpha ARROW_ALPHA]
                                [--arrow_width ARROW_WIDTH]
                                [--arrow_headwidth ARROW_HEADWIDTH]
                                [--arrow_headlength ARROW_HEADLENGTH]
                                [--arrow_headaxislength ARROW_HEADAXISLENGTH]
                                [--start_marker START_MARKER] [--start_size START_SIZE]
                                [--start_color START_COLOR] [--start_edgecolor START_EDGECOLOR]
                                [--start_label START_LABEL] [--end_marker END_MARKER]
                                [--end_size END_SIZE] [--end_color END_COLOR]
                                [--end_edgecolor END_EDGECOLOR] [--end_label END_LABEL]
                                [--show_markers] [--marker_marker MARKER_MARKER]
                                [--marker_size MARKER_SIZE] [--marker_color MARKER_COLOR]
                                [--marker_edgecolor MARKER_EDGECOLOR]
                                [--marker_linewidth MARKER_LINEWIDTH]
                                [--annotation_offset ANNOTATION_OFFSET ANNOTATION_OFFSET]
                                [--annotation_fontsize ANNOTATION_FONTSIZE]
                                [--annotation_weight {normal,bold}]
                                [--annotation_color ANNOTATION_COLOR]
                                [--annotation_bgcolor ANNOTATION_BGCOLOR]
                                [--annotation_edgecolor ANNOTATION_EDGECOLOR]
                                [--annotation_alpha ANNOTATION_ALPHA]
                                [--annotation_boxstyle ANNOTATION_BOXSTYLE]
                                [--show_legend] [--legend_frame] [--legend_loc LEGEND_LOC]
                                [--output OUTPUT] [--output_filename OUTPUT_FILENAME]
                                [--save_grid] [--save_points] [--show_plot]

PCA-FEL-KDE: Principal Component Analysis with Free Energy Landscape using Kernel Density Estimation

Performs PCA on MD trajectories and calculates Free Energy Landscape using KDE.
Saves results as PNG and SVG figures.

Options:
  -h, --help            Show this help message and exit
  --tpr_file TPR_FILE   GROMACS topology file (TPR)
  --xtc_file XTC_FILE   GROMACS trajectory file (XTC)
  --temperature TEMPERATURE
                        Temperature in Kelvin for free energy calculation (default: 310.0)
  --align               Align trajectory to reference (default: True)
  --n_components N_COMPONENTS
                        Number of principal components to compute (default: 10)
  --start_time_ps START_TIME_PS
                        Start time in picoseconds (default: 0.0)
  --end_time_ps END_TIME_PS
                        End time in picoseconds (0 = end of trajectory) (default: 0.0)
  --time_chosen_ns TIME_CHOSEN_NS [TIME_CHOSEN_NS ...]
                        Time markers in ns (default: 30 100 300 450)
  --time_chosen_ps TIME_CHOSEN_PS [TIME_CHOSEN_PS ...]
                        Time markers in ps (default: none)
  --xmin XMIN           Minimum value for X axis (PC1) - default: None (uses data min)
  --xmax XMAX           Maximum value for X axis (PC1) - default: None (uses data max)
  --ymin YMIN           Minimum value for Y axis (PC2) - default: None (uses data min)
  --ymax YMAX           Maximum value for Y axis (PC2) - default: None (uses data max)
  --bw_method BW_METHOD
                        Bandwidth method: "scott", "silverman", or float (default: scott)
  --grid_resolution GRID_RESOLUTION
                        Number of grid points per dimension (default: 200)
  --padding PADDING     Padding fraction around data (default: 0.0)
  --epsilon EPSILON     Small constant to avoid log(0) (default: 1e-10)

Plot Options:
  --figsize FIGSIZE FIGSIZE
                        Figure size in inches (default: 9 7)
  --font_size FONT_SIZE Base font size (default: 12)
  --dpi DPI             Output DPI for PNG (default: 600)
  --transparent         Make figure background transparent
  --cmap CMAP           Colormap for contour plot (default: jet)
  --levels LEVELS       Number of contour levels (default: 50)
  --cbar_label CBAR_LABEL
                        Colorbar label (default: "Free Energy (kcal/mol)")
  --xlabel XLABEL       X-axis label (default: PC1)
  --ylabel YLABEL       Y-axis label (default: PC2)
  --show_variance       Show variance percentage in axis labels (default: True)
  --title TITLE         Plot title (default: "Free Energy Landscape")
  --show_temperature_in_title
                        Add temperature to title

Arrow Options:
  --show_arrows         Show temporal direction arrows (default: True)
  --num_arrows NUM_ARROWS
                        Number of temporal arrows (default: 40)
  --arrow_length ARROW_LENGTH
                        Arrow length relative to plot size (default: 0.04)
  --arrow_color ARROW_COLOR
                        Arrow color (default: white)
  --arrow_alpha ARROW_ALPHA
                        Arrow transparency (default: 0.85)
  --arrow_width ARROW_WIDTH
                        Arrow width (default: 0.004)
  --arrow_headwidth ARROW_HEADWIDTH
                        Arrow head width (default: 4)
  --arrow_headlength ARROW_HEADLENGTH
                        Arrow head length (default: 5)
  --arrow_headaxislength ARROW_HEADAXISLENGTH
                        Arrow head axis length (default: 4)

Marker Options:
  --start_marker START_MARKER
                        Start point marker (default: *)
  --start_size START_SIZE
                        Start point size (default: 180)
  --start_color START_COLOR
                        Start point color (default: white)
  --start_edgecolor START_EDGECOLOR
                        Start point edge color (default: black)
  --start_label START_LABEL
                        Start point label (default: Start)
  --end_marker END_MARKER
                        End point marker (default: X)
  --end_size END_SIZE   End point size (default: 180)
  --end_color END_COLOR End point color (default: black)
  --end_edgecolor END_EDGECOLOR
                        End point edge color (default: white)
  --end_label END_LABEL End point label (default: End)
  --show_markers        Show time marker points (default: True)
  --marker_marker MARKER_MARKER
                        Time marker symbol (default: *)
  --marker_size MARKER_SIZE
                        Time marker size (default: 260)
  --marker_color MARKER_COLOR
                        Time marker color (default: yellow)
  --marker_edgecolor MARKER_EDGECOLOR
                        Time marker edge color (default: black)
  --marker_linewidth MARKER_LINEWIDTH
                        Marker line width (default: 1.5)

Annotation Options:
  --annotation_offset ANNOTATION_OFFSET ANNOTATION_OFFSET
                        Annotation offset in points (default: 8 8)
  --annotation_fontsize ANNOTATION_FONTSIZE
                        Annotation font size (default: 10)
  --annotation_weight {normal,bold}
                        Annotation font weight (default: bold)
  --annotation_color ANNOTATION_COLOR
                        Annotation text color (default: white)
  --annotation_bgcolor ANNOTATION_BGCOLOR
                        Annotation background color (default: black)
  --annotation_edgecolor ANNOTATION_EDGECOLOR
                        Annotation edge color (default: white)
  --annotation_alpha ANNOTATION_ALPHA
                        Annotation transparency (default: 0.75)
  --annotation_boxstyle ANNOTATION_BOXSTYLE
                        Annotation box style (default: round,pad=0.25)

Legend Options:
  --show_legend         Show legend (default: True)
  --legend_frame        Show legend frame (default: True)
  --legend_loc LEGEND_LOC
                        Legend location (default: best)

Output Options:
  --output OUTPUT       Output directory (default: pca_fel_results)
  --output_filename OUTPUT_FILENAME
                        Output filename base (saves as PNG and SVG) (default: FEL_temporal_direction.png)
  --save_grid           Save FEL grid data to TSV
  --save_points         Save point-wise FEL data to TSV
  --show_plot           Display plot interactively

Examples:
  # Basic analysis with default settings
  mec-property pca-fel-kde --tpr_file simulation.tpr --xtc_file trajectory.xtc

  # Analysis with custom time range and temperature
  mec-property pca-fel-kde --tpr_file sim.tpr --xtc_file sim.xtc \\
      --start_time_ps 10000 --end_time_ps 500000 --temperature 310

  # Custom axis limits
  mec-property pca-fel-kde --tpr_file sim.tpr --xtc_file sim.xtc \\
      --xmin -10 --xmax 10 --ymin -8 --ymax 8

  # Analysis with custom bandwidth and grid resolution
  mec-property pca-fel-kde --tpr_file sim.tpr --xtc_file sim.xtc \\
      --bw_method silverman --grid_resolution 300

  # Save additional data and show plot
  mec-property pca-fel-kde --tpr_file sim.tpr --xtc_file sim.xtc \\
      --save_grid --save_points --show_plot --output my_pca_analysis
"""
    print(help_text)

def print_rotation_help():
    """Print help for rotation command with df_rot option."""
    help_text = """
usage: mec-property rotation [-h] --tpr_files TPR_FILES [TPR_FILES ...] 
                             --xtc_files XTC_FILES [XTC_FILES ...] 
                             --start_time_ps START_TIME_PS 
                             --end_time_ps END_TIME_PS 
                             [--df_rot {1,2,3}] 
                             [--output_dir OUTPUT_DIR] [--selection SEL]
                             [--label LABEL] [--normalize]

Rotational Properties Analysis for MD Trajectories

Calculates rotational dynamics properties including:
- Angular momentum
- Torque
- Rotational energy
- Rotational diffusion coefficient via angular MSD

Options:
  -h, --help            Show this help message and exit
  --tpr_files TPR_FILES [TPR_FILES ...]
                        GROMACS topology files (TPR)
  --xtc_files XTC_FILES [XTC_FILES ...]
                        GROMACS trajectory files (XTC)
  --start_time_ps START_TIME_PS
                        Start time for analysis (picoseconds)
  --end_time_ps END_TIME_PS
                        End time for analysis (picoseconds)
  --df_rot {1,2,3}     Degrees of freedom for rotational diffusion (default: 3)
                        ⟨θ²⟩ = 2·D_rot·t (1 DOF, df_rot=1)
                        ⟨θ²⟩ = 4·D_rot·t (2 DOF, df_rot=2)
                        ⟨θ²⟩ = 6·D_rot·t (3 DOF, df_rot=3)
  --output_dir OUTPUT_DIR
                        Output directory for results (default: rotational_analysis)
  --selection SEL       MDAnalysis selection for every property (default: all)
  --label LABEL         Text that opens every figure title
                        (default: the last folder of --output_dir)
  --normalize           Draw distributions as probability densities (area = 1).
                        By default they are frames per bin of the stated width.

Examples:
  # Basic analysis with default 3 DOF
  mec-property rotation --tpr_files sim.tpr --xtc_files sim.xtc \\
      --start_time_ps 10000 --end_time_ps 500000

  # Analysis with 1 DOF (for membrane proteins)
  mec-property rotation --tpr_files sim.tpr --xtc_files sim.xtc \\
      --start_time_ps 10000 --end_time_ps 500000 --df_rot 1

  # Analysis with 2 DOF
  mec-property rotation --tpr_files sim.tpr --xtc_files sim.xtc \\
      --start_time_ps 10000 --end_time_ps 500000 --df_rot 2 \\
      --output_dir my_rotation_results
"""
    print(help_text)

def print_pca_help():
    """Print help for pca command."""
    help_text = """
usage: mec-property pca [-h] --tpr_files TPR_FILES [TPR_FILES ...] 
                        --xtc_files XTC_FILES [XTC_FILES ...]
                        --input_len_chain INPUT_LEN_CHAIN
                        --residue_selection RESIDUE_SELECTION
                        --start_time_ps START_TIME_PS
                        [--temperature TEMPERATURE] [--bins BINS]
                        [--output OUTPUT]

PCA Analysis with Free Energy Landscape (Histogram-based)

Performs PCA on MD trajectories and calculates Free Energy Landscape
using 2D histogram binning (not KDE).

Options:
  -h, --help            Show this help message and exit
  --tpr_files TPR_FILES [TPR_FILES ...]
                        GROMACS topology files (TPR)
  --xtc_files XTC_FILES [XTC_FILES ...]
                        GROMACS trajectory files (XTC)
  --input_len_chain INPUT_LEN_CHAIN
                        Chain lengths: fix=A:1273,B:1273,C:1273
  --residue_selection RESIDUE_SELECTION
                        Per-chain domains: "A:RBD=319:541,NTD=13:303;B:FP=788:806,HR1=910:984"
  --start_time_ps START_TIME_PS
                        Start time in picoseconds
  --temperature TEMPERATURE
                        Temperature in Kelvin (default: 310)
  --bins BINS          Number of bins for 2D histogram (default: 50)
  --output OUTPUT      Output directory (default: pca_results)

Note: For KDE-based FEL, use 'pca-fel-kde' command instead.
"""
    print(help_text)

def print_general_help():
    """Print general help for mec-property command."""
    help_text = """
Mechanical Properties Analysis for MD Trajectories

Available commands:
  rmsd         - Root Mean Square Deviation analysis
  rmsd-domains - Per-domain RMSD (structural integrity of each domain)
  rmsf         - Root Mean Square Fluctuations (per-residue)
  dccm         - Dynamic Cross-Correlation Matrix
  pca          - Principal Component Analysis with FEL (histogram-based)
  pca-fel-kde  - PCA with FEL using Kernel Density Estimation (KDE)
  rotation     - Rotational properties (angular momentum, torque, diffusion)
  angle        - Angle between vectors analysis

For help on a specific command:
  mec-property <command> --help

Examples:
  # RMSD analysis
  mec-property rmsd --tpr_files sim.tpr --xtc_files sim.xtc \\
      --residue_selection "A:RBD=319:541" --start_time_ps 10000

  # Per-domain RMSD (structural integrity)
  mec-property rmsd-domains --tpr_files rep1.tpr --xtc_files rep1.xtc \\
      --domains spike --chain_lengths "A:1273,B:1273,C:1273"

  # DCCM analysis
  mec-property dccm --tpr_files sim.tpr --xtc_files sim.xtc \\
      --input_len_chain "fix=A:1273,B:1273,C:1273" \\
      --residue_selection "A:RBD=319:541" --start_time_ps 10000

  # PCA with FEL (histogram-based)
  mec-property pca --tpr_files sim.tpr --xtc_files sim.xtc \\
      --input_len_chain "fix=A:1273,B:1273,C:1273" \\
      --residue_selection "A:RBD=319:541" --start_time_ps 10000

  # PCA with FEL using KDE (recommended for smoother landscapes)
  mec-property pca-fel-kde --tpr_file sim.tpr --xtc_file sim.xtc \\
      --temperature 310 --start_time_ps 10000 --end_time_ps 500000

  # Rotational analysis with 1 DOF
  mec-property rotation --tpr_files sim.tpr --xtc_files sim.xtc \\
      --start_time_ps 10000 --end_time_ps 500000 --df_rot 1

  # Vector angle analysis
  mec-property angle --tpr_files sim.tpr --xtc_files sim.xtc \\
      --chains_vector_v1 "A:319:541" --chains_vector_v2 "A:788:806"
"""
    print(help_text)

def main():
    if len(sys.argv) > 1 and sys.argv[1] in ['--version', '-V']:
        from mechanical_properties import __version__
        print(f"mec-property {__version__}")
        sys.exit(0)

    # Check if no arguments or just --help
    if len(sys.argv) == 1 or sys.argv[1] in ['--help', '-h']:
        print_general_help()
        sys.exit(0)
    
    # Check for command-specific help
    if len(sys.argv) > 1 and sys.argv[1] in ['rmsd', 'rmsd-domains', 'rmsf', 'dccm', 'pca', 'pca-fel-kde', 'rotation', 'angle',
                                             'glycotransfer', 'swap-homolog', 'disulfides']:
        if len(sys.argv) > 2 and sys.argv[2] in ['--help', '-h']:
            command = sys.argv[1]
            if command == 'rotation':
                print_rotation_help()
                sys.exit(0)
            elif command == 'pca':
                print_pca_help()
                sys.exit(0)
            elif command == 'pca-fel-kde':
                print_pca_fel_kde_help()
                sys.exit(0)
            else:
                # Pass through to the actual script for other commands
                script_name = {
                    "rmsd": "rmsd_analysis.py",
                    "rmsd-domains": "rmsd_domains.py",
                    "rmsf": "rmsf.py",
                    "dccm": "dccm.py",
                    "angle": "v1_v2_angles.py",
                    "glycotransfer": "structure/glycotransfer.py",
                    "swap-homolog": "structure/swap_homolog.py",
                    "disulfides": "structure/disulfides.py"
                }[command]
                try:
                    result = run_script(script_name, ['--help'])
                    sys.exit(result.returncode)
                except FileNotFoundError as e:
                    print(f"Error: {e}", file=sys.stderr)
                    sys.exit(1)
                return
    
    parser = argparse.ArgumentParser(
        description="Mechanical Properties Analysis for MD Trajectories",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        add_help=False  # We'll handle help manually
    )
    
    parser.add_argument("command",
                       choices=["rmsd", "rmsd-domains", "rmsf", "dccm", "pca", "pca-fel-kde", "rotation", "angle",
                                "glycotransfer", "swap-homolog", "disulfides"],
                       help="Analysis command to execute")
    
    # Parse known args to get command, pass rest to subparser
    args, remaining = parser.parse_known_args()
    
    # Map commands to script names
    script_map = {
        "rmsd": "rmsd_analysis.py",
        "rmsd-domains": "rmsd_domains.py",
        "rmsf": "rmsf.py",
        "dccm": "dccm.py",
        "pca": "pca_fel.py",
        "pca-fel-kde": "pca_fel_kde.py",
        "rotation": "rotational_properties.py",
        "angle": "v1_v2_angles.py",
        # structure building: nested paths resolve through get_script_path
        "glycotransfer": "structure/glycotransfer.py",
        "swap-homolog": "structure/swap_homolog.py",
        "disulfides": "structure/disulfides.py"
    }
    
    script_name = script_map[args.command]
    
    try:
        # For rotation command, ensure df_rot is passed if specified
        if args.command == "rotation":
            # Check if df_rot is in remaining args
            df_rot_provided = False
            for i, arg in enumerate(remaining):
                if arg == '--df_rot' and i+1 < len(remaining):
                    df_rot_provided = True
                    # Validate df_rot value
                    try:
                        df_val = int(remaining[i+1])
                        if df_val not in [1, 2, 3]:
                            print(f"Error: df_rot must be 1, 2, or 3. Got: {df_val}", file=sys.stderr)
                            sys.exit(1)
                    except ValueError:
                        print(f"Error: df_rot must be an integer (1, 2, or 3)", file=sys.stderr)
                        sys.exit(1)
                    break
            
            # If df_rot not provided, add default
            if not df_rot_provided:
                remaining.extend(['--df_rot', '3'])
                print("Note: Using default df_rot=3 (3 DOF: ⟨θ²⟩ = 6·D_rot·t)", file=sys.stderr)
        
        # For pca-fel-kde command, ensure required arguments are present
        elif args.command == "pca-fel-kde":
            # Check if tpr_file is provided
            tpr_provided = False
            for i, arg in enumerate(remaining):
                if arg == '--tpr_file' and i+1 < len(remaining):
                    tpr_provided = True
                    break
            
            if not tpr_provided:
                print("Error: --tpr_file is required for pca-fel-kde command", file=sys.stderr)
                sys.exit(1)
            
            # Check if xtc_file is provided
            xtc_provided = False
            for i, arg in enumerate(remaining):
                if arg == '--xtc_file' and i+1 < len(remaining):
                    xtc_provided = True
                    break
            
            if not xtc_provided:
                print("Error: --xtc_file is required for pca-fel-kde command", file=sys.stderr)
                sys.exit(1)
        
        result = run_script(script_name, remaining)
        sys.exit(result.returncode)
    except FileNotFoundError as e:
        print(f"Error: {e}", file=sys.stderr)
        print(f"Please ensure the script {script_name} exists in the scripts directory", file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print("\nInterrupted by user", file=sys.stderr)
        sys.exit(130)

if __name__ == '__main__':
    main()
