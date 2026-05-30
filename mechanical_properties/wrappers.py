#!/usr/bin/env python3
"""
Wrappers for individual scripts to be used as console commands
"""

import sys
import subprocess
import argparse
from pathlib import Path

def get_scripts_dir():
    """Get the directory containing the scripts"""
    package_root = Path(__file__).parent
    return package_root / "scripts"

def get_bin_dir():
    """Get the bin directory"""
    package_root = Path(__file__).parent
    return package_root / "bin"

def run_all_analysis():
    """Wrapper for the complete pipeline"""
    bin_dir = get_bin_dir()
    script_path = bin_dir / "run_all_analysis.sh"
    
    # Make sure the script is executable
    if script_path.exists():
        script_path.chmod(0o755)
        # Pass all arguments to the script
        cmd = [str(script_path)] + sys.argv[1:]
        subprocess.run(cmd)
    else:
        print(f"Error: Pipeline script not found at {script_path}", file=sys.stderr)
        print("Please ensure bin/run_all_analysis.sh exists", file=sys.stderr)
        sys.exit(1)

def calculate_angles():
    """Wrapper for script_calculate_angles_timeseries.py"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "script_calculate_angles_timeseries.py"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    # Remove the wrapper name from argv and execute the script
    original_argv = sys.argv.copy()
    sys.argv = [str(script_path)] + original_argv[1:]
    
    try:
        exec(open(script_path).read())
    finally:
        sys.argv = original_argv

def angular_momentum():
    """Wrapper for rotational_analysis.py (formerly time_serie_angular_momentum.py)"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "rotational_analysis.py"
    
    # Check if the new filename exists, otherwise try the old one
    if not script_path.exists():
        script_path = scripts_dir / "time_serie_angular_momentum.py"
    
    if not script_path.exists():
        print(f"Error: Script not found at {script_path}", file=sys.stderr)
        print("Please ensure rotational_analysis.py exists in the scripts directory", file=sys.stderr)
        sys.exit(1)
    
    # Remove the wrapper name from argv and execute the script
    original_argv = sys.argv.copy()
    sys.argv = [str(script_path)] + original_argv[1:]
    
    try:
        exec(open(script_path).read())
    finally:
        sys.argv = original_argv

def plot_momentum():
    """Wrapper for figures_momentum.py"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "figures_momentum.py"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    # Remove the wrapper name from argv and execute the script
    original_argv = sys.argv.copy()
    sys.argv = [str(script_path)] + original_argv[1:]
    
    try:
        exec(open(script_path).read())
    finally:
        sys.argv = original_argv

def fix_columns():
    """Wrapper for correction_coluns_files_tsv.py"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "correction_coluns_files_tsv.py"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    # Remove the wrapper name from argv and execute the script
    original_argv = sys.argv.copy()
    sys.argv = [str(script_path)] + original_argv[1:]
    
    try:
        exec(open(script_path).read())
    finally:
        sys.argv = original_argv

def extract_properties():
    """Wrapper for bin/extract_physical_properties.sh"""
    bin_dir = get_bin_dir()
    script_path = bin_dir / "extract_physical_properties.sh"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    script_path.chmod(0o755)
    cmd = [str(script_path)] + sys.argv[1:]
    subprocess.run(cmd)

def rotational_analysis():
    """Wrapper for rotational_analysis.py (formerly rotational_properties.py)"""
    scripts_dir = get_scripts_dir()
    
    # Try the new script name first
    script_path = scripts_dir / "rotational_analysis.py"
    
    # If not found, try the old name
    if not script_path.exists():
        script_path = scripts_dir / "rotational_properties.py"
    
    if not script_path.exists():
        print(f"Error: Script not found. Tried:", file=sys.stderr)
        print(f"  - {scripts_dir}/rotational_analysis.py", file=sys.stderr)
        print(f"  - {scripts_dir}/rotational_properties.py", file=sys.stderr)
        sys.exit(1)
    
    # Remove the wrapper name from argv and execute the script
    original_argv = sys.argv.copy()
    sys.argv = [str(script_path)] + original_argv[1:]
    
    try:
        exec(open(script_path).read())
    finally:
        sys.argv = original_argv

def main():
    """Main entry point for the CLI"""
    parser = argparse.ArgumentParser(
        description="Membrane Elasticity and Curvature (MEC) Analysis Tools",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run complete pipeline
  mec-property run-all-analysis --tpr_files file1.tpr file2.tpr --xtc_files file1.xtc file2.xtc

  # Run rotational analysis with 1 DOF
  mec-property rotational-analysis --tpr_files file1.tpr --xtc_files file1.xtc \\
      --start_time_ps 0 --end_time_ps 100000 --df_rot 1

  # Run rotational analysis with 2 DOF
  mec-property rotational-analysis --tpr_files file1.tpr --xtc_files file1.xtc \\
      --start_time_ps 0 --end_time_ps 100000 --df_rot 2

  # Run rotational analysis with 3 DOF (default)
  mec-property rotational-analysis --tpr_files file1.tpr --xtc_files file1.xtc \\
      --start_time_ps 0 --end_time_ps 100000

  # Calculate angles between helices
  mec-property calculate-angles --input file.gro --output angles.tsv
        """
    )
    
    subparsers = parser.add_subparsers(dest='command', help='Available commands')
    
    # Add subparsers for each command with their specific arguments
    subparsers.add_parser('run-all-analysis', help='Run complete analysis pipeline')
    subparsers.add_parser('calculate-angles', help='Calculate angles between helices')
    subparsers.add_parser('plot-momentum', help='Generate plots for momentum analysis')
    subparsers.add_parser('fix-columns', help='Fix column headers in output files')
    subparsers.add_parser('extract-properties', help='Extract physical properties')
    
    # Angular momentum command with df_rot support
    angular_parser = subparsers.add_parser('angular-momentum', help='Calculate angular momentum over trajectory')
    angular_parser.add_argument('--tpr_files', nargs='+', required=True, help='TPR files')
    angular_parser.add_argument('--xtc_files', nargs='+', required=True, help='XTC files')
    angular_parser.add_argument('--start_time_ps', type=float, required=True, help='Start time in picoseconds')
    angular_parser.add_argument('--end_time_ps', type=float, required=True, help='End time in picoseconds')
    angular_parser.add_argument('--df_rot', type=int, default=6, choices=[1, 2, 3],
                               help='Degrees of freedom for rotational diffusion: 1, 2, or 3. '
                                    'Default 6 refers to scaling factor (2, 4, or 6 respectively). '
                                    '⟨θ²⟩ = 2·D_rot·t (1 DOF), ⟨θ²⟩ = 4·D_rot·t (2 DOF), ⟨θ²⟩ = 6·D_rot·t (3 DOF)')
    angular_parser.add_argument('--output_dir', default='rotational_analysis', help='Output directory')
    
    # Rotational analysis command (same as angular-momentum but more descriptive)
    rotational_parser = subparsers.add_parser('rotational-analysis', help='Run complete rotational analysis with diffusion calculation')
    rotational_parser.add_argument('--tpr_files', nargs='+', required=True, help='TPR files')
    rotational_parser.add_argument('--xtc_files', nargs='+', required=True, help='XTC files')
    rotational_parser.add_argument('--start_time_ps', type=float, required=True, help='Start time in picoseconds')
    rotational_parser.add_argument('--end_time_ps', type=float, required=True, help='End time in picoseconds')
    rotational_parser.add_argument('--df_rot', type=int, default=6, choices=[1, 2, 3],
                               help='Degrees of freedom for rotational diffusion: 1, 2, or 3. '
                                    'Default 6 refers to scaling factor (2, 4, or 6 respectively). '
                                    '⟨θ²⟩ = 2·D_rot·t (1 DOF), ⟨θ²⟩ = 4·D_rot·t (2 DOF), ⟨θ²⟩ = 6·D_rot·t (3 DOF)')
    rotational_parser.add_argument('--output_dir', default='rotational_analysis', help='Output directory')
    
    args = parser.parse_args()
    
    # Route to appropriate function
    if args.command == 'run-all-analysis':
        run_all_analysis()
    elif args.command == 'calculate-angles':
        calculate_angles()
    elif args.command == 'angular-momentum':
        angular_momentum()
    elif args.command == 'rotational-analysis':
        rotational_analysis()
    elif args.command == 'plot-momentum':
        plot_momentum()
    elif args.command == 'fix-columns':
        fix_columns()
    elif args.command == 'extract-properties':
        extract_properties()
    else:
        parser.print_help()
        sys.exit(1)

if __name__ == "__main__":
    main()
