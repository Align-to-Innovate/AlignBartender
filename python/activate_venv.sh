#!/bin/bash
# Convenience script to activate the virtual environment

source venv/bin/activate
echo "✅ Virtual environment activated"
echo "Python: $(python --version)"
echo "CLI: bartender --version"
bartender --version
