# NISTBartender Pipeline Examples

This directory contains example data and scripts for running the NISTBartender pipeline.

## Quick Start

### Full Pipeline (One Command)

Run all stages with a single script:

```bash
# From repository root
./examples/run_pipeline.sh examples/config/test_simple.yaml

# Or from examples/ directory
cd examples
./run_pipeline.sh config/test_simple.yaml
```

**Note:** Config file paths should be relative to where you run the command from.

### Step-by-Step Pipeline

Run each stage individually:

```bash
# Stage 1: Parse FASTQ files → extract barcodes
bartender parse --config config/test_simple.yaml

# Stage 2: Cluster barcodes → identify unique sequences
bartender cluster --config config/test_simple.yaml

# Stage 3: Merge length variants → correct indel errors
bartender merge --config config/test_simple.yaml

# Stage 4: Sort and de-jackpot → remove PCR duplicates
bartender sort --config config/test_simple.yaml

# Stage 5: Trim → filter low-abundance barcodes
bartender trim --config config/test_simple.yaml
```

## Test Data

- `input/` - Small test FASTQ files (10 reads)
- `config/test_simple.yaml` - Configuration for test data
- `test_output/` - Output directory (created automatically)

## Expected Results

With the test data, you should see:

- **Parse**: 10 reads → 10 valid barcodes across 5 samples (A1, B2, C3, D4, E5)
- **Cluster**: 4 unique forward barcodes, 4 unique reverse barcodes
- **Merge**: 0 merges (all barcodes same length)
- **Sort**: 10 reads → 5 after de-jackpotting (50% PCR duplicates)
- **Trim**: 4 barcode pairs, 1 marked as chimera

## Output Files

After running the full pipeline, you'll have:

```
test_output/
├── test_run_forward_lintags.txt          # Parsed forward barcodes
├── test_run_reverse_lintags.txt          # Parsed reverse barcodes
├── test_run_forward_barcode.csv          # Forward clusters
├── test_run_forward_cluster.csv          # Forward cluster details
├── test_run_reverse_barcode.csv          # Reverse clusters
├── test_run_reverse_cluster.csv          # Reverse cluster details
├── test_run_forward_merged_barcode.csv   # Merged forward clusters
├── test_run_forward_merged_cluster.csv   # Merged forward details
├── test_run_reverse_merged_barcode.csv   # Merged reverse clusters
├── test_run_reverse_merged_cluster.csv   # Merged reverse details
├── test_run.sorted_counts.csv            # De-jackpotted counts
├── test_run.raw_sorted_counts.csv        # Raw counts (before de-jackpotting)
├── test_run.trimmed_sorted_counts.csv    # Final output (de-jackpotted, trimmed)
└── test_run.trimmed_raw_sorted_counts.csv # Final raw output (trimmed only)
```

## Configuration

Key parameters in `config/test_simple.yaml`:

```yaml
# Input/Output
input_directory: "./examples/input"
output_directory: "./examples/test_output"
output_file_label: "test_run"

# FASTQ files
forward_fastq: "forward_test.fastq"
reverse_fastq: "reverse_test.fastq"

# Clustering
cluster_cutoff_frequency: 1      # Min reads per cluster
max_cluster_distance: 4          # Max edit distance for clustering
cluster_merge_threshold: 8.0     # Threshold for merging lengths

# Filtering
sorted_barcode_threshold: 1      # Min count for final output
```

## Next Steps

After validating with test data:

1. Create your own config file based on `config/example.yaml`
2. Point to your FASTQ files (must be gzipped: `.fastq.gz`)
3. Adjust thresholds for your dataset size:
   - `cluster_cutoff_frequency: 100` for real data (vs. 1 for test)
   - `sorted_barcode_threshold: 10` for real data (vs. 1 for test)
4. Run the pipeline!

## Troubleshooting

- **No barcodes found**: Check regex patterns match your sequence structure
- **Too many clusters**: Increase `cluster_cutoff_frequency`
- **Missing samples**: Verify multi-tag sequences and sample_ids list
- **High PCR duplication**: Normal if jackpotting occurred, UMIs handle this

---

## Running the Full Pipeline

To run the NISTBartender pipeline:

### Basic Command

```bash
cd /Users/moderna/Projects/align/refactor/groq-seq-pipeline/pipeline_prototype_nextflow/NISTBartender

./run_full_pipeline.sh
```

### What it does

This runs all 5 stages sequentially:
1. **Stage 1 (Parsing)**: Reads FASTQ files, extracts barcodes
2. **Stage 2 (Clustering)**: Clusters similar barcodes using bartender
3. **Stage 3 (Merging)**: Merges forward/reverse barcodes
4. **Stage 4 (Sorting)**: Sorts by read count
5. **Stage 5 (Trimming)**: Removes jackpots and low-count barcodes

### Configuration

The `run_full_pipeline.sh` script uses hardcoded paths in the config file. To modify settings:

```bash
# Edit the config
nano python/config.yaml  # or whatever config file it uses

# Or check what the script references
cat run_full_pipeline.sh
```

### Output

Final output: `trimmed_sorted_counts.csv` with de-jackpotted barcode counts

### Monitor Progress

The pipeline prints progress to stdout. From our last run:
- **Runtime**: ~4 hours for 1.6B reads
- **Memory**: Peaks at ~18GB during Stage 4 (sorting)
