#!/usr/bin/env python3
"""
Setup script for mechanical properties analysis package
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
    version="1.0.0",
    author="Anacleto Silva de Souza",
    author_email="anacletosilvadesouza@usp.br",
    description="Mechanical properties analysis for molecular dynamics trajectories",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/anacletosouza/mechanical_properties",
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
        ],
    },
    package_data={
        'mechanical_properties': ['bin/*', 'scripts/*.py'],
    },
    include_package_data=True,
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "License :: OSI Approved :: MIT License",
        "Operating System :: POSIX :: Linux",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Topic :: Scientific/Engineering :: Chemistry",
    ],
)
