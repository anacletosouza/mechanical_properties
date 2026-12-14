#!/usr/bin/env python3
"""
Mechanical Properties Analysis Toolkit
"""

from .wrappers import (
    calculate_angles,
    angular_momentum,
    plot_momentum,
    fix_columns,
    extract_properties,
    run_all_analysis
)

__version__ = "1.1.0"
__author__ = "Anacleto Silva de Souza"
__email__ = "anacletosilvadesouza@usp.br"

__all__ = [
    'calculate_angles',
    'angular_momentum',
    'plot_momentum',
    'fix_columns',
    'extract_properties',
    'run_all_analysis'
]
