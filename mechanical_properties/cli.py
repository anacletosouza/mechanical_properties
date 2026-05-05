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

def main():
    parser = argparse.ArgumentParser(
        description="Mechanical Properties Analysis for MD Trajectories",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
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

Available commands:
  rmsd      - Root Mean Square Deviation analysis
  rmsf      - Root Mean Square Fluctuations (per-residue)
  dccm      - Dynamic Cross-Correlation Matrix
  pca       - Principal Component Analysis with FEL
  rotation  - Rotational properties (angular momentum, torque, diffusion)
  angle     - Angle between vectors analysis
        """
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
        result = run_script(script_name, remaining)
        sys.exit(result.returncode)
    except FileNotFoundError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print("\nInterrupted by user", file=sys.stderr)
        sys.exit(130)

if __name__ == '__main__':
    main()
