#!/usr/bin/env python3
"""
Setup script for mechanical properties analysis package.

Mec_Property: Mechanical Properties Analysis Toolkit for molecular dynamics analysis of all-atom and coarse-grained models
"""

from setuptools import setup, find_packages
import os

# read README.md
with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

# read requirements.txt
with open("requirements.txt", "r", encoding="utf-8") as f:
    requirements = f.read().splitlines()

setup(
    name="mechanical_properties",
    version="1.3.0",
    author="Anacleto Silva de Souza",
    author_email="anacletosilvadesouza@usp.br",
    description="Mec_Property: Mechanical Properties Analysis Toolkit for molecular dynamics analysis of all-atom and coarse-grained models",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/anacletosouza/mechanical_properties",
    license="Apache-2.0",
    license_files=["LICENSE", "NOTICE"],
    packages=find_packages(),
    install_requires=requirements,
    python_requires=">=3.8",
    entry_points={
        'console_scripts': [
            'mec-property=mechanical_properties.cli:main',
            'run-all-analysis=mechanical_properties.wrappers:run_all_analysis', 
            'calculate-angles=mechanical_properties.wrappers:calculate_angles',
            'angular-momentum=mechanical_properties.wrappers:angular_momentum',
            'plot-momentum=mechanical_properties.wrappers:plot_momentum',
            'fix-columns=mechanical_properties.wrappers:fix_columns',
            'extract-properties=mechanical_properties.wrappers:extract_properties',
            'rotational-analysis=mechanical_properties.wrappers:rotational_analysis',
            'pca-fel-kde=mechanical_properties.wrappers:pca_fel_kde',
            'glycotransfer=mechanical_properties.wrappers:glycotransfer',
            'swap-homolog=mechanical_properties.wrappers:swap_homolog',
            'disulfides=mechanical_properties.wrappers:disulfides',
        ],
    },
    package_data={
        'mechanical_properties': [
            'bin/*', 
            'examples/*',
            'bin/*.sh',
            'scripts/*.py',
            'scripts/pca_fel_kde.py',
            'scripts/rotational_properties.py',
            'scripts/rmsd_analysis.py',
            'scripts/rmsf.py',
            'scripts/dccm.py',
            'scripts/pca_fel.py',
            'scripts/v1_v2_angles.py',
            'scripts/_plain_axes.py',
            'scripts/structure/*.py',
            'scripts/structure/*.md',
            'examples/*/*',
        ],
    },
    include_package_data=True,
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: Apache Software License",
        "Operating System :: POSIX :: Linux",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Topic :: Scientific/Engineering :: Chemistry",
        "Topic :: Scientific/Engineering :: Physics",
    ],
    
    extras_require={
        'pca': ['scikit-learn>=1.0.0', 'scipy>=1.7.0'],
        'rotation': ['numpy>=1.21.0', 'scipy>=1.7.0'],
        'visualization': ['matplotlib>=3.4.0', 'seaborn>=0.11.0'],
        'full': [
            'scikit-learn>=1.0.0',
            'scipy>=1.7.0',
            'matplotlib>=3.4.0',
            'seaborn>=0.11.0',
            'MDAnalysis>=2.0.0',
        ],
    },
    project_urls={
        'Bug Reports': 'https://github.com/anacletosouza/mechanical_properties/issues',
        'Source': 'https://github.com/anacletosouza/mechanical_properties',
        'Documentation': 'https://github.com/anacletosouza/mechanical_properties/README.md',
    },
)
