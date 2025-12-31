"""
Command-line interface for NISTBartender

Click-based CLI with subcommands for each pipeline stage
"""

import click
from pathlib import Path
from .config import load_config, save_config, get_default_config
from .logger import setup_logger
from .parser import Parser
from .clusterer import Clusterer
from .sorter import Sorter
from .__version__ import __version__


@click.group()
@click.version_option(version=__version__)
def cli():
    """NISTBartender: Dual-barcode sequencing analysis pipeline
    
    Process paired-end FASTQ files to extract, cluster, and analyze
    molecular barcodes for lineage tracing experiments.
    """
    pass


@cli.command()
@click.option('--output', '-o', required=True, help='Output config file path')
def init(output):
    """Create a default configuration file"""
    config = get_default_config()
    save_config(config, output)
    click.echo(f"Created default config: {output}")
    click.echo("Edit this file with your parameters before running the pipeline.")


@cli.command()
@click.option('--config', '-c', required=True, help='Config YAML/JSON file')
@click.option('--max-reads', '-n', type=int, help='Max reads to parse (overrides config)')
@click.option('--threads', '-t', type=int, help='Number of parsing threads (overrides config)')
def parse(config, max_reads, threads):
    """Parse FASTQ files and extract barcodes"""
    cfg = load_config(config)
    
    # Override config with CLI args if provided
    if max_reads:
        cfg['max_parse_reads'] = max_reads
    if threads:
        cfg['parsing_threads'] = threads
    
    logger = setup_logger(cfg['output_directory'], 'parsing')
    logger.info("=" * 60)
    logger.info("NISTBartender - Barcode Parsing")
    logger.info("=" * 60)
    
    parser = Parser(cfg, logger)
    
    num_reads = cfg['max_parse_reads'] if cfg['max_parse_reads'] > 0 else None
    parser.parse_double_barcodes(num_reads=num_reads)
    
    logger.info("Parsing complete!")


@cli.command()
@click.option('--config', '-c', required=True, help='Config YAML/JSON file')
def cluster(config):
    """Generate bartender clustering command
    
    Displays command to run externally on Linux/AWS system.
    Clustering requires bartender-1.1 installation.
    """
    cfg = load_config(config)
    logger = setup_logger(cfg['output_directory'], 'clustering')
    
    # Generate commands for forward and reverse
    for direction in ['forward', 'reverse']:
        logger.info("")
        logger.info(f"=== {direction.upper()} Barcode Clustering ===")
        
        clusterer = Clusterer(cfg, logger)
        
        label = cfg['output_file_label']
        input_file = f"{cfg['output_directory']}/{label}_{direction}_lintags.txt"
        output_prefix = f"{cfg['output_directory']}/{label}_{direction}"
        
        clusterer.cluster_barcodes(input_file, output_prefix)


@cli.command()
@click.option('--config', '-c', required=True, help='Config YAML/JSON file')
def merge(config):
    """Merge barcode clusters of different lengths"""
    cfg = load_config(config)
    logger = setup_logger(cfg['output_directory'], 'clustering')
    
    logger.info("=" * 60)
    logger.info("NISTBartender - Cluster Merging")
    logger.info("=" * 60)
    
    # Merge forward clusters
    logger.info("\nMerging FORWARD clusters...")
    clusterer_fwd = Clusterer(cfg, logger)
    label = cfg['output_file_label']
    output_dir = cfg['output_directory']
    
    # Add flank lengths to get total barcode length
    flank_length = cfg.get('lintag_flank_length', 5)
    fwd_total_length = cfg['forward_lintag_length'][1] + (flank_length * 2)
    
    # Get forward spike-in barcodes
    fwd_spikeins = cfg.get('forward_spikein', [])
    
    clusterer_fwd.merge_different_lengths(
        output_prefix=f"{output_dir}/{label}_forward",
        lintag_length=fwd_total_length,  # nominal length including flanks
        indel_prob=cfg['indel_probabilities'],
        auto_merge_substrings=True,
        spike_in_barcodes=fwd_spikeins
    )
    
    # Merge reverse clusters
    logger.info("\nMerging REVERSE clusters...")
    clusterer_rev = Clusterer(cfg, logger)
    
    rev_total_length = cfg['reverse_lintag_length'][1] + (flank_length * 2)
    
    # Get reverse spike-in barcodes
    rev_spikeins = cfg.get('reverse_spikein', [])
    
    clusterer_rev.merge_different_lengths(
        output_prefix=f"{output_dir}/{label}_reverse",
        lintag_length=rev_total_length,  # nominal length including flanks
        indel_prob=cfg['indel_probabilities'],
        auto_merge_substrings=True,
        spike_in_barcodes=rev_spikeins
    )
    
    logger.info("Cluster merging complete!")


@cli.command()
@click.option('--config', '-c', required=True, help='Config YAML/JSON file')
def sort(config):
    """Sort and de-jackpot barcodes by sample"""
    cfg = load_config(config)
    logger = setup_logger(cfg['output_directory'], 'sorting')
    
    logger.info("=" * 60)
    logger.info("NISTBartender - Barcode Sorting")
    logger.info("=" * 60)
    
    sorter = Sorter(cfg, logger)
    sorter.sort_barcodes()
    
    logger.info("Sorting complete!")


@cli.command()
@click.option('--config', '-c', required=True, help='Config YAML/JSON file')
@click.option('--threshold', '-t', type=int, help='Count threshold (overrides config)')
def trim(config, threshold):
    """Trim low-count barcodes and mark chimeras"""
    cfg = load_config(config)
    logger = setup_logger(cfg['output_directory'], 'sorting')
    
    logger.info("=" * 60)
    logger.info("NISTBartender - Barcode Trimming")
    logger.info("=" * 60)
    
    sorter = Sorter(cfg, logger)
    sorter.threshold_sorted_barcodes(threshold=threshold)
    
    logger.info("Trimming complete!")


@cli.command()
@click.option('--config', '-c', required=True, help='Config YAML/JSON file')
@click.option('--skip-cluster', is_flag=True, help='Skip clustering step (run externally)')
def pipeline(config, skip_cluster):
    """Run full pipeline: parse -> [cluster] -> merge -> sort -> trim
    
    Clustering is skipped by default (requires external execution).
    Run individual commands if you need custom parameters.
    """
    cfg = load_config(config)
    
    click.echo("=" * 60)
    click.echo("NISTBartender - Full Pipeline")
    click.echo("=" * 60)
    click.echo("")
    
    # Step 1: Parse
    click.echo("Step 1/5: Parsing FASTQ files...")
    ctx = click.get_current_context()
    ctx.invoke(parse, config=config)
    click.echo("")
    
    # Step 2: Cluster (show command)
    if not skip_cluster:
        click.echo("Step 2/5: Clustering (external command)...")
        click.echo("Note: Run clustering externally, then continue with merge step.")
        ctx.invoke(cluster, config=config)
        click.echo("")
        click.echo("After clustering completes, run:")
        click.echo(f"  bartender merge --config {config}")
        return
    else:
        click.echo("Step 2/5: Clustering (skipped)")
        click.echo("")
    
    # Step 3: Merge
    click.echo("Step 3/5: Merging length variants...")
    ctx.invoke(merge, config=config)
    click.echo("")
    
    # Step 4: Sort
    click.echo("Step 4/5: Sorting and de-jackpotting...")
    ctx.invoke(sort, config=config)
    click.echo("")
    
    # Step 5: Trim
    click.echo("Step 5/5: Trimming low-count barcodes...")
    ctx.invoke(trim, config=config)
    click.echo("")
    
    click.echo("=" * 60)
    click.echo("Pipeline complete!")
    click.echo("=" * 60)


if __name__ == '__main__':
    cli()
