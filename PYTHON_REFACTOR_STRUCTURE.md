# Python Refactor Structure Analysis and Recommendations

**Date**: December 31, 2025  
**Purpose**: Document current Python implementation and future Nextflow integration strategy

## Current Structure

```
python/
├── nist_bartender/          # Main package
│   ├── __init__.py
│   ├── __version__.py
│   ├── cli.py              # Click CLI with subcommands
│   ├── config.py           # YAML configuration handling
│   ├── logger.py           # Logging utilities
│   ├── parser.py           # Barcode parser (FASTQ → lintags)
│   ├── clusterer.py        # Bartender-1.1 interface
│   ├── sorter.py           # Post-processing and sorting
│   └── utils/              # Shared utilities
│       ├── __init__.py
│       ├── distances.py    # Levenshtein and sequence distance
│       ├── fast_lintag_matcher.py  # Efficient pattern matching
│       ├── quality.py      # FASTQ quality score handling
│       ├── regex_gen.py    # Dynamic regex generation
│       └── sequence.py     # Sequence manipulation
├── tests/                   # Test suite
│   ├── __init__.py
│   └── fixtures/           # Test data
├── bartender-1.1/           # External C++ clustering tool
├── setup.py                 # Package setup with C++ compilation
├── pyproject.toml           # Modern Python packaging config
├── requirements.txt         # Runtime dependencies
├── requirements-dev.txt     # Development dependencies
├── MANIFEST.in             # Package data files
├── README.md               # Python-specific documentation
├── activate_venv.sh        # Virtual environment helper
└── venv/                   # Virtual environment (not committed)
```

## What's Working Well

### ✅ **Strong Foundation**

1. **Modern Python Packaging**
   - Uses both `setup.py` and `pyproject.toml` (PEP 517/518)
   - Proper dependency management
   - Entry point defined: `bartender` CLI command
   - Custom build to compile bartender-1.1 C++ components

2. **Clean Module Separation**
   - `parser.py` - Handles FASTQ parsing and barcode extraction
   - `clusterer.py` - Interfaces with bartender-1.1 clustering
   - `sorter.py` - Post-processing, UMI de-jackpotting, sorting
   - Clear single-responsibility design

3. **Professional CLI**
   - Click framework for command-line interface
   - Five subcommands: `parse`, `cluster`, `merge`, `sort`, `trim`
   - YAML-based configuration
   - Proper help text and error messages

4. **Utilities Package**
   - Well-organized helper functions
   - Reusable across modules
   - Performance-optimized (e.g., `fast_lintag_matcher.py`)

5. **Configuration Management**
   - YAML format (human-readable)
   - Centralized config handling in `config.py`
   - Validation and error checking

6. **Test Infrastructure**
   - Tests directory with fixtures
   - Ready for pytest implementation
   - Test data separation

## Future Nextflow Integration Structure

### Recommended Organization

```
AlignBartender/
├── bin/                                    # Executable scripts (Nextflow-callable)
│   ├── bartender_parse.py                 # Parse FASTQ → lintags
│   ├── bartender_cluster.py               # Generate clustering commands
│   ├── bartender_merge.py                 # Merge length variants
│   ├── bartender_sort.py                  # Sort and de-jackpot
│   └── bartender_trim.py                  # Trim low-abundance barcodes
│
├── lib/                                    # Python library modules
│   └── nist_bartender/                    # Moved from python/nist_bartender/
│       ├── __init__.py
│       ├── __version__.py
│       ├── config.py
│       ├── logger.py
│       ├── parser.py
│       ├── clusterer.py
│       ├── sorter.py
│       ├── merger.py                      # Split from sorter if needed
│       ├── trimmer.py                     # Split from sorter if needed
│       └── utils/
│           ├── __init__.py
│           ├── distances.py
│           ├── fast_lintag_matcher.py
│           ├── quality.py
│           ├── regex_gen.py
│           └── sequence.py
│
├── modules/                                # Nextflow process definitions
│   └── local/
│       ├── bartender_parse/
│       │   ├── main.nf                    # Parse process
│       │   └── meta.yml                   # Module metadata
│       ├── bartender_cluster/
│       │   ├── main.nf                    # Clustering process
│       │   └── meta.yml
│       ├── bartender_merge/
│       │   ├── main.nf                    # Merge process
│       │   └── meta.yml
│       ├── bartender_sort/
│       │   ├── main.nf                    # Sort/de-jackpot process
│       │   └── meta.yml
│       └── bartender_trim/
│           ├── main.nf                    # Trim process
│           └── meta.yml
│
├── subworkflows/                           # Reusable subworkflows
│   └── local/
│       └── dual_barcode_analysis/
│           ├── main.nf                    # Complete bartender pipeline
│           └── meta.yml                   # Subworkflow metadata
│
├── workflows/                              # Main workflow definitions
│   └── bartender.nf                       # Top-level workflow entry point
│
├── conf/                                   # Nextflow configurations
│   ├── base.config                        # Resource requirements
│   ├── modules.config                     # Module-specific settings
│   ├── test.config                        # Test profile
│   └── aws.config                         # AWS Batch configuration
│
├── assets/                                 # Static reference files
│   ├── samplesheet_schema.json           # Input validation schema
│   ├── test_config.yaml                  # Example configuration
│   └── NO_FILE                           # Nextflow placeholder
│
├── tests/                                  # Test suite
│   ├── test_parser.py                    # Unit tests
│   ├── test_sorter.py
│   ├── test_integration.py               # Integration tests
│   └── fixtures/                         # Test data
│
├── docs/                                   # Documentation
│   ├── PYTHON_IMPLEMENTATION.md
│   ├── NEXTFLOW_WORKFLOW.md
│   ├── AWS_BATCH_GUIDE.md
│   └── API_REFERENCE.md
│
├── examples/                               # Shared with C# version
│   ├── config/
│   ├── input/
│   └── test_output/
│
├── nextflow.config                         # Main Nextflow config
├── pyproject.toml                          # Python package config
├── setup.py                                # Python package setup
├── requirements.txt                        # Python dependencies
├── CHANGELOG.md                            # Version history
└── README.md                               # Main repository README
```

## Detailed Recommendations

### 1. Executable Scripts in `bin/`

**Purpose**: Create standalone executables for each pipeline step that Nextflow can call

**Implementation**:
```python
#!/usr/bin/env python3
# bin/bartender_parse.py

"""
Nextflow-compatible wrapper for barcode parsing step.
Reads from stdin or files, writes to stdout or files.
"""

import sys
import click
from pathlib import Path

# Add lib/ to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent / 'lib'))

from nist_bartender import parser, config, logger

@click.command()
@click.option('--forward', required=True, help='Forward FASTQ file')
@click.option('--reverse', required=True, help='Reverse FASTQ file')
@click.option('--config', required=True, help='Configuration YAML')
@click.option('--output-dir', required=True, help='Output directory')
def main(forward, reverse, config_file, output_dir):
    """Parse FASTQ files to extract barcodes."""
    # Implementation
    pass

if __name__ == '__main__':
    main()
```

**Benefits**:
- Each script is independently testable
- Clear input/output contracts
- Nextflow-friendly (takes files, produces files)
- Can be run standalone for debugging

### 2. Move Python Library to `lib/`

**Rationale**: 
- Nextflow convention uses `bin/` for executables, `lib/` for libraries
- Separates callable scripts from reusable modules
- Matches groq-seq-pipeline structure

**Migration**:
```bash
mkdir -p lib
mv python/nist_bartender lib/
# Update imports in bin/ scripts to reference lib/nist_bartender
```

### 3. Bartender-1.1 as External Dependency

**Current**: Bundled in `python/bartender-1.1/` with custom compilation in `setup.py`

**Recommended**:
- Keep compilation logic for local development
- For production/Nextflow: Use containerized version
- Document installation in `docs/EXTERNAL_DEPENDENCIES.md`
- Nextflow modules can use pre-built containers

**Container Strategy**:
```dockerfile
FROM python:3.11-slim

# Install bartender-1.1
RUN apt-get update && apt-get install -y build-essential git
RUN git clone https://github.com/LaoZZZZZ/bartender-1.1.git /opt/bartender
RUN cd /opt/bartender && make all
ENV PATH="/opt/bartender/bin:${PATH}"

# Install nist_bartender Python package
COPY lib/nist_bartender /app/lib/nist_bartender
COPY bin /app/bin
COPY setup.py pyproject.toml /app/
RUN pip install -e /app
```

### 4. Configuration Strategy

**Current**: YAML-based with `config.py` parser

**Recommendations**:

**A. Keep YAML for complex configurations**
```yaml
# config.yaml - Full configuration
input:
  forward_reads: path/to/forward.fastq.gz
  reverse_reads: path/to/reverse.fastq.gz
umi_settings:
  forward_length_range: [14, 30]
  reverse_length_range: [14, 30]
multi_tags:
  - sequence: "AACCGGTT"
    sample_id: "Sample_01"
# ... extensive configuration
```

**B. Add CSV manifest for batch processing**
```csv
# samplesheet.csv - Nextflow-style manifest
sample_id,forward_reads,reverse_reads,config_yaml
Sample01,data/S01_R1.fastq.gz,data/S01_R2.fastq.gz,configs/default.yaml
Sample02,data/S02_R1.fastq.gz,data/S02_R2.fastq.gz,configs/default.yaml
```

**C. Add JSON schema for validation**
```json
{
  "$schema": "http://json-schema.org/draft-07/schema#",
  "type": "object",
  "properties": {
    "sample_id": {"type": "string"},
    "forward_reads": {"type": "string", "format": "uri"},
    "reverse_reads": {"type": "string", "format": "uri"}
  },
  "required": ["sample_id", "forward_reads", "reverse_reads"]
}
```

### 5. Nextflow Module Structure

**Process Template**:
```groovy
// modules/local/bartender_parse/main.nf

process BARTENDER_PARSE {
    tag "$meta.id"
    label 'process_medium'
    
    conda "bioconda::python=3.11 conda-forge::click conda-forge::pyyaml"
    container "${ workflow.containerEngine == 'singularity' ?
        'docker://bartender:latest' :
        'bartender:latest' }"
    
    input:
    tuple val(meta), path(forward_fastq), path(reverse_fastq), path(config_yaml)
    
    output:
    tuple val(meta), path("${prefix}_forward_lintags.txt"), emit: forward_lintags
    tuple val(meta), path("${prefix}_reverse_lintags.txt"), emit: reverse_lintags
    tuple val(meta), path("${prefix}_parse_stats.txt")    , emit: stats
    path "versions.yml"                                     , emit: versions
    
    when:
    task.ext.when == null || task.ext.when
    
    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    
    """
    bartender_parse.py \\
        --forward ${forward_fastq} \\
        --reverse ${reverse_fastq} \\
        --config ${config_yaml} \\
        --output-dir . \\
        --prefix ${prefix} \\
        $args
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
        nist_bartender: \$(python -c "from nist_bartender import __version__; print(__version__.__version__)")
    END_VERSIONS
    """
    
    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_forward_lintags.txt
    touch ${prefix}_reverse_lintags.txt
    touch ${prefix}_parse_stats.txt
    echo "${task.process}:" > versions.yml
    """
}
```

### 6. Subworkflow Design

**Complete Pipeline**:
```groovy
// subworkflows/local/dual_barcode_analysis/main.nf

include { BARTENDER_PARSE   } from '../../../modules/local/bartender_parse/main'
include { BARTENDER_CLUSTER } from '../../../modules/local/bartender_cluster/main'
include { BARTENDER_MERGE   } from '../../../modules/local/bartender_merge/main'
include { BARTENDER_SORT    } from '../../../modules/local/bartender_sort/main'
include { BARTENDER_TRIM    } from '../../../modules/local/bartender_trim/main'

workflow DUAL_BARCODE_ANALYSIS {
    take:
    samples // channel: [ val(meta), path(forward), path(reverse), path(config) ]
    
    main:
    ch_versions = Channel.empty()
    
    // Step 1: Parse FASTQ files
    BARTENDER_PARSE(samples)
    ch_versions = ch_versions.mix(BARTENDER_PARSE.out.versions)
    
    // Step 2: Cluster barcodes (external on Linux)
    BARTENDER_CLUSTER(
        BARTENDER_PARSE.out.forward_lintags,
        BARTENDER_PARSE.out.reverse_lintags
    )
    ch_versions = ch_versions.mix(BARTENDER_CLUSTER.out.versions)
    
    // Step 3: Merge length variants
    BARTENDER_MERGE(
        BARTENDER_CLUSTER.out.forward_clusters,
        BARTENDER_CLUSTER.out.reverse_clusters
    )
    ch_versions = ch_versions.mix(BARTENDER_MERGE.out.versions)
    
    // Step 4: Sort and de-jackpot
    BARTENDER_SORT(
        BARTENDER_MERGE.out.merged_clusters
    )
    ch_versions = ch_versions.mix(BARTENDER_SORT.out.versions)
    
    // Step 5: Trim low-abundance
    BARTENDER_TRIM(
        BARTENDER_SORT.out.sorted_counts
    )
    ch_versions = ch_versions.mix(BARTENDER_TRIM.out.versions)
    
    emit:
    lintags          = BARTENDER_PARSE.out.forward_lintags
    clusters         = BARTENDER_CLUSTER.out.forward_clusters
    merged_clusters  = BARTENDER_MERGE.out.merged_clusters
    sorted_counts    = BARTENDER_SORT.out.sorted_counts
    trimmed_counts   = BARTENDER_TRIM.out.trimmed_counts
    versions         = ch_versions
}
```

### 7. Testing Strategy

**Unit Tests** (Current `tests/` directory):
```python
# tests/test_parser.py
import pytest
from nist_bartender import parser

def test_parse_forward_read():
    """Test forward read parsing"""
    # Implementation
    pass

def test_parse_reverse_read():
    """Test reverse read parsing"""
    pass

def test_quality_filtering():
    """Test quality score filtering"""
    pass
```

**Integration Tests** (New):
```python
# tests/test_integration.py
import pytest
import subprocess
from pathlib import Path

def test_full_pipeline():
    """Test complete pipeline execution"""
    # Run through all steps
    pass

def test_nextflow_stub():
    """Test Nextflow stub execution"""
    result = subprocess.run([
        'nextflow', 'run', 'main.nf',
        '-profile', 'test,docker',
        '-stub'
    ])
    assert result.returncode == 0
```

**Nextflow Tests**:
```bash
# Test with stub (fast)
nextflow run main.nf -profile test,docker -stub

# Test with real data (slow)
nextflow run main.nf -profile test,docker --input test_samplesheet.csv
```

## Implementation Phases

### Phase 1: Structure Preparation (Current)
- ✅ Python implementation complete
- ✅ CLI functional
- ✅ Tests infrastructure present
- 📋 **Next**: Document structure (this file)

### Phase 2: Nextflow Compatibility (Future)
- Create `bin/` executables
- Move library to `lib/`
- Add manifest/samplesheet support
- Container strategy for bartender-1.1
- Module metadata files

### Phase 3: Nextflow Module Implementation
- Create process definitions
- Add stub runs for testing
- Module-specific configs
- Resource requirements

### Phase 4: Subworkflow Integration
- Combine modules into subworkflow
- Add conditional branching
- Error handling and retries
- Output publishing

### Phase 5: Testing & Documentation
- Integration tests
- AWS Batch configuration
- Complete documentation
- Example workflows

### Phase 6: Production Deployment
- Container builds
- CI/CD pipeline
- Version management
- Release process

## Migration Checklist

When ready to implement Nextflow structure:

- [ ] Create `bin/` directory with executable scripts
- [ ] Move `python/nist_bartender/` to `lib/nist_bartender/`
- [ ] Update imports in executables to reference `lib/`
- [ ] Create `modules/local/` with process definitions
- [ ] Create `subworkflows/local/dual_barcode_analysis/`
- [ ] Add `nextflow.config` with base configuration
- [ ] Create `conf/base.config` with resource requirements
- [ ] Add `assets/` with test data and schemas
- [ ] Update `README.md` for Nextflow usage
- [ ] Add Dockerfile for containerization
- [ ] Create AWS Batch configuration
- [ ] Add integration tests
- [ ] Update CHANGELOG.md

## Key Design Principles

1. **Separation of Concerns**
   - Executables in `bin/` (Nextflow entry points)
   - Library code in `lib/` (reusable logic)
   - Process definitions in `modules/` (Nextflow processes)
   - Workflows in `subworkflows/` and `workflows/` (orchestration)

2. **Independent Testing**
   - Each module can be tested standalone
   - Stub runs for quick validation
   - Integration tests for full pipeline

3. **Flexible Deployment**
   - Local execution (development)
   - Docker/Singularity containers (production)
   - AWS Batch (cloud scale-out)

4. **Backward Compatibility**
   - Keep existing Python CLI functional
   - Nextflow as additional interface
   - Shared configuration formats

5. **Documentation-First**
   - Document before implementing
   - Clear migration path
   - Examples for each component

## References

- **Similar Implementation**: groq-seq-pipeline longread processing subworkflow
- **Nextflow Best Practices**: https://nextflow.io/docs/latest/developer/nextflow.html
- **nf-core Modules**: https://nf-co.re/docs/contributing/modules
- **Python Packaging**: https://packaging.python.org/

---

**Status**: Documentation complete, awaiting implementation decision  
**Next Steps**: Review with team, prioritize Nextflow integration timeline
