# NISTBartender Python CLI

A Python command-line interface for dual barcode parsing and analysis from Illumina sequencing data.

## Quick Start

```bash
# From the python/ directory:

# 1. Create virtual environment
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# 2. Install package
pip install -e .

# 3. Run parser
bartender parse --config ../examples/config/example.yaml
```

For detailed documentation, see:
- **[Quick Start Guide](../docs/QUICK_START.md)** - Step-by-step tutorial
- **[Complete Documentation](../docs/README_PYTHON.md)** - Full Python implementation docs
- **[Project Organization](../docs/PROJECT_ORGANIZATION.md)** - Directory structure

## Installation

### Option 1: Editable Install (for development)
```bash
cd python/
python -m venv venv
source venv/bin/activate
pip install -e .
```

### Option 2: Regular Install
```bash
cd python/
pip install .
```

## Usage

The `bartender` CLI provides five subcommands for the analysis pipeline.

**Important**: Run commands from the repository root, as config files use paths relative to root:

```bash
# From the repository root directory:
cd /path/to/NISTBartender

# Parse FASTQ files to extract barcodes
bartender parse --config examples/config/test_simple.yaml

# Cluster barcodes (generates command for external execution)
bartender cluster --config examples/config/example.yaml

# Merge length variants
bartender merge --config examples/config/example.yaml

# Sort and de-jackpot using UMIs
bartender sort --config examples/config/example.yaml

# Trim low-abundance barcodes
bartender trim --config examples/config/example.yaml
```

Alternatively, use absolute paths in your config files or run from the directory containing your data.

## Configuration

Configuration files use YAML format. See `../examples/config/` for examples:
- `example.yaml` - Full configuration with 96 samples
- `test_simple.yaml` - Simple test configuration with 25 samples

Key configuration sections:
- **Input/Output**: File paths and labels
- **UMI Settings**: Length ranges for UMI tags
- **Multi-tags**: Sample multiplexing sequences
- **Lineage Tags**: Barcode extraction patterns
- **Quality Filters**: Minimum quality scores
- **Clustering**: Bartender algorithm parameters

## Examples

Example data is shared with the C# version in `../examples/`:
- `../examples/config/` - YAML configuration files
- `../examples/input/` - Test FASTQ files
- `../examples/test_output/` - Sample outputs

## External Dependencies

The clustering step requires **bartender-1.1** (external tool, Linux):
- See [`../docs/EXTERNAL_DEPENDENCIES.md`](../docs/EXTERNAL_DEPENDENCIES.md) for installation
- NISTBartender generates the commands to run
- Typical workflow: Parse locally → Cluster on Linux/AWS → Merge/Sort/Trim locally

## Development

```bash
# Install development dependencies
pip install -r requirements-dev.txt

# Run tests (when available)
pytest tests/

# Install package in editable mode
pip install -e .
```

## Architecture

The Python CLI mirrors the C# WPF GUI functionality:

- **parser.py** - FASTQ parsing and barcode extraction
- **clusterer.py** - Bartender wrapper and length merging
- **sorter.py** - UMI de-duplication and sorting
- **cli.py** - Command-line interface
- **config.py** - YAML configuration management
- **utils/** - Distance metrics, quality scores, regex generation

## Differences from C# Version

- **Configuration**: YAML files instead of XML
- **Interface**: CLI instead of GUI
- **Clustering**: External execution required (same as current C# workflow)
- **Threading**: Uses Python's ThreadPoolExecutor
- **DataFrames**: Uses pandas instead of custom data structures

## Support

- See `../docs/` for comprehensive documentation
- Check `../examples/` for configuration examples
- Original C# version documentation in `../csharp/` directory
