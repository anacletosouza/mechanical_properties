#!/usr/bin/env python3
"""
Mechanical Properties Analysis Toolkit for Molecular Dynamics Trajectories

A comprehensive set of tools for analyzing mechanical properties from MD simulations:
- RMSD/RMSF analysis
- PCA with Free Energy Landscapes (FEL)
- Dynamic Cross-Correlation Matrices (DCCM)
- Rotational properties (angular momentum, torque, diffusion)
- Vector angle calculations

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

def print_rotation_help():
    """Print help for rotation command with df_rot option."""
    help_text = """
usage: mec-property rotation [-h] --tpr_files TPR_FILES [TPR_FILES ...] 
                             --xtc_files XTC_FILES [XTC_FILES ...] 
                             --start_time_ps START_TIME_PS 
                             --end_time_ps END_TIME_PS 
                             [--df_rot {1,2,3}] 
                             [--output_dir OUTPUT_DIR]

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

def print_general_help():
    """Print general help for mec-property command."""
    help_text = """
Mechanical Properties Analysis for MD Trajectories

Available commands:
  rmsd      - Root Mean Square Deviation analysis
  rmsf      - Root Mean Square Fluctuations (per-residue)
  dccm      - Dynamic Cross-Correlation Matrix
  pca       - Principal Component Analysis with FEL
  rotation  - Rotational properties (angular momentum, torque, diffusion)
  angle     - Angle between vectors analysis

For help on a specific command:
  mec-property <command> --help

Examples:
  # RMSD analysis
  mec-property rmsd --tpr_files sim.tpr --xtc_files sim.xtc \\
      --residue_selection "A:RBD=319:541" --start_time_ps 10000

  # DCCM analysis
  mec-property dccm --tpr_files sim.tpr --xtc_files sim.xtc \\
      --input_len_chain "fix=A:1273,B:1273,C:1273" \\
      --residue_selection "A:RBD=319:541" --start_time_ps 10000

  # PCA with FEL
  mec-property pca --tpr_files sim.tpr --xtc_files sim.xtc \\
      --input_len_chain "fix=A:1273,B:1273,C:1273" \\
      --residue_selection "A:RBD=319:541" --start_time_ps 10000

  # Rotational analysis with 1 DOF
  mec-property rotation --tpr_files sim.tpr --xtc_files sim.xtc \\
      --start_time_ps 10000 --end_time_ps 500000 --df_rot 1

  # Vector angle analysis
  mec-property angle --tpr_files sim.tpr --xtc_files sim.xtc \\
      --chains_vector_v1 "A:319:541" --chains_vector_v2 "A:788:806"
"""
    print(help_text)

def main():
    # Check if no arguments or just --help
    if len(sys.argv) == 1 or sys.argv[1] in ['--help', '-h']:
        print_general_help()
        sys.exit(0)
    
    # Check for command-specific help
    if len(sys.argv) > 1 and sys.argv[1] in ['rmsd', 'rmsf', 'dccm', 'pca', 'rotation', 'angle']:
        if len(sys.argv) > 2 and sys.argv[2] in ['--help', '-h']:
            command = sys.argv[1]
            if command == 'rotation':
                print_rotation_help()
                sys.exit(0)
            else:
                # Pass through to the actual script for other commands
                script_name = {
                    "rmsd": "rmsd_analysis.py",
                    "rmsf": "rmsf.py",
                    "dccm": "dccm.py",
                    "pca": "pca_fel.py",
                    "angle": "v1_v2_angles.py"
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
                       choices=["rmsd", "rmsf", "dccm", "pca", "rotation", "angle"],
                       help="Analysis command to execute")
    
    # Parse known args to get command, pass rest to subparser
    args, remaining = parser.parse_known_args()
    
    # Map commands to script names
    script_map = {
        "rmsd": "rmsd_analysis.py",
        "rmsf": "rmsf.py",
        "dccm": "dccm.py",
        "pca": "pca_fel.py",
        "rotation": "rotational_properties.py",
        "angle": "v1_v2_angles.py"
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
