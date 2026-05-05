#!/usr/bin/env python3
"""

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
    script_path = package_dir / "scripts" / script_name
    return str(script_path)

...

if __name__ == '__main__':
    main()
