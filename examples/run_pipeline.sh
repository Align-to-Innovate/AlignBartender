#!/bin/bash
# NISTBartender Full Pipeline Script
# 
# Runs the complete barcode analysis pipeline:
#   1. Parse    - Extract barcodes from FASTQ files
#   2. Cluster  - Identify unique barcode sequences
#   3. Merge    - Correct indel errors
#   4. Sort     - Remove PCR duplicates
#   5. Trim     - Filter low-abundance barcodes
#
# Usage: ./run_pipeline.sh <config_file>
#
# Example:
#   ./run_pipeline.sh config/test_simple.yaml

set -e  # Exit on error

# Show usage if no config provided
if [ $# -eq 0 ]; then
    echo "ERROR: No config file specified"
    echo ""
    echo "Usage: $0 <config_file>"
    echo ""
    echo "Example:"
    echo "  $0 config/test_simple.yaml"
    echo ""
    echo "Available configs in this directory:"
    ls -1 config/*.yaml 2>/dev/null || echo "  (none found)"
    exit 1
fi

# Get the directory where this script is located
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_ROOT="$( cd "$SCRIPT_DIR/.." && pwd )"

# Get config file from argument
CONFIG="$1"

# Convert to absolute path
if [[ "$CONFIG" = /* ]]; then
    # Already absolute
    CONFIG_ABSOLUTE="$CONFIG"
else
    # Relative path - resolve it
    if [ -f "$CONFIG" ]; then
        CONFIG_ABSOLUTE="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
    elif [ -f "$SCRIPT_DIR/$CONFIG" ]; then
        CONFIG_ABSOLUTE="$SCRIPT_DIR/$CONFIG"
    else
        echo "ERROR: Config file not found: $CONFIG"
        exit 1
    fi
fi

# Check if config file exists
if [ ! -f "$CONFIG_ABSOLUTE" ]; then
    echo "ERROR: Config file not found: $CONFIG_ABSOLUTE"
    exit 1
fi

# Change to repository root so relative paths in config work correctly
cd "$REPO_ROOT"

# Activate virtual environment if it exists
if [ -f "python/venv/bin/activate" ]; then
    source python/venv/bin/activate
elif [ -f "venv/bin/activate" ]; then
    source venv/bin/activate
fi

# Check if bartender command is available
if ! command -v bartender &> /dev/null; then
    echo "ERROR: bartender command not found"
    echo ""
    echo "Please install nist-bartender:"
    echo "  pip install -e python/"
    echo ""
    echo "Or activate your virtual environment that has it installed."
    exit 1
fi

echo "============================================================"
echo "NISTBartender Full Pipeline"
echo "============================================================"
echo "Working directory: $REPO_ROOT"
echo "Config file: $CONFIG_ABSOLUTE"
echo "============================================================"
echo ""

# Stage 1: Parse FASTQ files
echo "STAGE 1: Parsing FASTQ files..."
bartender parse --config "$CONFIG_ABSOLUTE"
echo ""

# Stage 2: Cluster barcodes
echo "STAGE 2: Clustering barcodes..."
bartender cluster --config "$CONFIG_ABSOLUTE"
echo ""

# Stage 3: Merge length variants
echo "STAGE 3: Merging length variants..."
bartender merge --config "$CONFIG_ABSOLUTE"
echo ""

# Stage 4: Sort and de-jackpot
echo "STAGE 4: Sorting and de-jackpotting..."
bartender sort --config "$CONFIG_ABSOLUTE"
echo ""

# Stage 5: Trim low-abundance barcodes
echo "STAGE 5: Trimming low-abundance barcodes..."
bartender trim --config "$CONFIG_ABSOLUTE"
echo ""

echo "============================================================"
echo "Pipeline Complete!"
echo "============================================================"
