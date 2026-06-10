#!/usr/bin/env python3
"""
Setup script for phaserX: Haplotype Phaser and Analysis Pipeline
"""

from setuptools import setup, find_packages

with open("README.md", "r", encoding="utf-8") as fh:
    long_description = fh.read()

with open("requirements.txt", "r", encoding="utf-8") as f:
    requirements = [line.strip() for line in f if line.strip() and not line.startswith("#")]

setup(
    name="phaserX",
    version="1.0.0",
    author="Peter",
    description="Haplotype Phaser and Analysis Pipeline for somatic variant phasing",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/peter-sona/phaserX.git",
    packages=find_packages(),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: POSIX :: Linux",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    python_requires=">=3.8",
    install_requires=requirements,
    entry_points={
        "console_scripts": [
            "phaserX=phaserX.cli:main",
        ],
    },
    include_package_data=True,
)
