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
    
    sys.argv[0] = str(script_path)
    exec(open(script_path).read())

def angular_momentum():
    """Wrapper for time_serie_angular_momentum.py"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "time_serie_angular_momentum.py"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    sys.argv[0] = str(script_path)
    exec(open(script_path).read())

def plot_momentum():
    """Wrapper for figures_momentum.py"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "figures_momentum.py"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    sys.argv[0] = str(script_path)
    exec(open(script_path).read())

def fix_columns():
    """Wrapper for correction_coluns_files_tsv.py"""
    scripts_dir = get_scripts_dir()
    script_path = scripts_dir / "correction_coluns_files_tsv.py"
    
    if not script_path.exists():
        print(f"Error: Script not found: {script_path}", file=sys.stderr)
        sys.exit(1)
    
    sys.argv[0] = str(script_path)
    exec(open(script_path).read())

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

if __name__ == "__main__":
    print("Available commands:")
    print("  mec-property          - Main CLI interface")
    print("  run-all-analysis      - Run complete pipeline")
    print("  calculate-angles      - Calculate angles between helices")
    print("  angular-momentum      - Calculate angular momentum over trajectory")
    print("  plot-momentum         - Generate plots for momentum analysis")
    print("  fix-columns           - Fix column headers in output files")
    print("  extract-properties    - Extract physical properties")
