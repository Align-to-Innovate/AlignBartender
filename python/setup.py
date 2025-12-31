"""
Setup script for nist-bartender package with bartender-1.1 C++ compilation
"""
import os
import subprocess
import sys
from pathlib import Path
from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext


class BartenderBuild(build_ext):
    """Custom build command to compile bartender-1.1 C++ binaries"""
    
    def run(self):
        """Compile bartender-1.1 using make"""
        bartender_dir = Path(__file__).parent / 'bartender-1.1'
        
        if not bartender_dir.exists():
            print("ERROR: bartender-1.1 directory not found!", file=sys.stderr)
            print("Expected location:", bartender_dir, file=sys.stderr)
            sys.exit(1)
        
        print("=" * 60)
        print("Compiling bartender-1.1 C++ components...")
        print("=" * 60)
        
        # Clean first
        try:
            subprocess.run(['make', 'clean'], 
                         cwd=bartender_dir, 
                         check=False,
                         capture_output=True)
        except Exception:
            pass  # Clean may fail if nothing to clean
        
        # Compile all bartender components
        try:
            result = subprocess.run(['make', 'all'], 
                                  cwd=bartender_dir, 
                                  check=True,
                                  capture_output=True,
                                  text=True)
            print(result.stdout)
            if result.stderr:
                print(result.stderr, file=sys.stderr)
        except subprocess.CalledProcessError as e:
            print("ERROR: Failed to compile bartender-1.1", file=sys.stderr)
            print("stdout:", e.stdout, file=sys.stderr)
            print("stderr:", e.stderr, file=sys.stderr)
            sys.exit(1)
        
        # Check that binaries were created
        binaries = [
            'bartender_single',
            'bartender_extractor', 
            'bartender_combiner'
        ]
        
        for binary in binaries:
            binary_path = bartender_dir / binary
            if not binary_path.exists():
                print(f"ERROR: {binary} was not compiled successfully", file=sys.stderr)
                sys.exit(1)
            print(f"✓ Compiled: {binary}")
        
        print("=" * 60)
        print("bartender-1.1 compilation completed successfully!")
        print("=" * 60)
        
        # Continue with standard extension building (if any)
        super().run()


# Read long description from README
readme_path = Path(__file__).parent / 'README.md'
long_description = readme_path.read_text(encoding='utf-8') if readme_path.exists() else ''

# Setup configuration
setup(
    name="nist-bartender",
    version="0.1.0",
    description="Dual-barcode sequencing analysis pipeline for Illumina platforms (includes bartender-1.1)",
    long_description=long_description,
    long_description_content_type="text/markdown",
    author="NIST",
    author_email="nist@example.com",
    url="https://github.com/djross22/NISTBartender",
    license="MIT",
    packages=[
        'nist_bartender',
        'nist_bartender.utils',
    ],
    package_dir={'': '.'},
    python_requires='>=3.9',
    install_requires=[
        "pandas>=2.0.0",
        "pyyaml>=6.0",
        "click>=8.0",
        "numpy>=1.24.0",
        "tqdm>=4.65.0",
    ],
    extras_require={
        'dev': [
            "pytest>=7.0",
            "pytest-cov>=4.0",
            "black>=23.0",
            "mypy>=1.0",
            "flake8>=6.0",
        ],
    },
    entry_points={
        'console_scripts': [
            'bartender=nist_bartender.cli:cli',
        ],
    },
    # Custom build command for bartender-1.1
    cmdclass={
        'build_ext': BartenderBuild,
    },
    # Include bartender-1.1 files
    package_data={
        'nist_bartender': [
            '../bartender-1.1/bartender_single',
            '../bartender-1.1/bartender_extractor',
            '../bartender-1.1/bartender_combiner',
            '../bartender-1.1/bartender_single_com',
            '../bartender-1.1/bartender_extractor_com',
            '../bartender-1.1/bartender_combiner_com',
        ],
    },
    include_package_data=True,
    zip_safe=False,  # Can't zip because of C++ binaries
    classifiers=[
        "Development Status :: 3 - Alpha",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Programming Language :: Python :: 3.12",
        "Programming Language :: C++",
    ],
    keywords="bioinformatics sequencing barcodes lineage-tracing bartender",
)
