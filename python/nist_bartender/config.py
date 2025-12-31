"""
Configuration management: Load/save YAML and JSON config files

Replaces XML parameter persistence from C# version
"""

import yaml
import json
from pathlib import Path
from typing import Dict, Any


def load_config(config_path: str) -> Dict[str, Any]:
    """Load configuration from YAML or JSON file
    
    Args:
        config_path: Path to config file (.yaml, .yml, or .json)
        
    Returns:
        Configuration dictionary
        
    Raises:
        ValueError: If file format is unsupported
        FileNotFoundError: If config file doesn't exist
    """
    path = Path(config_path)
    
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {config_path}")
    
    if path.suffix in ['.yaml', '.yml']:
        with open(path) as f:
            config = yaml.safe_load(f)
    elif path.suffix == '.json':
        with open(path) as f:
            config = json.load(f)
    else:
        raise ValueError(f"Unsupported config format: {path.suffix}. Use .yaml, .yml, or .json")
    
    validate_config(config)
    return config


def save_config(config: Dict[str, Any], output_path: str):
    """Save configuration as YAML file
    
    Args:
        config: Configuration dictionary
        output_path: Path for output file
    """
    path = Path(output_path)
    
    with open(path, 'w') as f:
        yaml.dump(config, f, default_flow_style=False, sort_keys=False)


def validate_config(config: Dict[str, Any]) -> bool:
    """Validate required configuration parameters
    
    Args:
        config: Configuration dictionary
        
    Returns:
        True if valid
        
    Raises:
        ValueError: If required keys are missing
    """
    required = [
        'input_directory',
        'output_directory',
        'output_file_label',
    ]
    
    for key in required:
        if key not in config:
            raise ValueError(f"Missing required config key: {key}")
    
    return True


def get_default_config() -> Dict[str, Any]:
    """Return default configuration dictionary
    
    Returns:
        Default configuration with all parameters
    """
    return {
        # Input/Output
        'input_directory': '',
        'output_directory': '',
        'output_file_label': 'output',
        'forward_fastq_files': [],
        'reverse_fastq_files': [],
        
        # UMI tags (list format: [length] or [min, max])
        'forward_umi_length': [8],
        'reverse_umi_length': [8],
        
        # Multi-tags (list of dicts with 'sequence' and 'id' keys)
        'forward_multi_tags': [],
        'reverse_multi_tags': [],
        'extra_multi_tags': [],  # Non-combinatorial pairs
        
        # Multi-tag flanking sequences
        'forward_multi_flank': '',
        'reverse_multi_flank': '',
        'multi_flank_length': 10,
        'multi_tag_flank_errors': 0,  # 0 or 1
        
        # Spacers
        'forward_spacer_length': [0],
        'reverse_spacer_length': [0],
        'spacer_ins_rate': 0.0,
        'spacer_del_rate': 0.0,
        
        # Lineage tags (min-nominal-max format)
        'forward_lintag_length': [35, 37, 41],
        'reverse_lintag_length': [35, 37, 41],
        'forward_lintag_regex': '',
        'reverse_lintag_regex': '',
        'lintag_flank_length': 10,
        'lintag_flank_errors': 0,  # 0 or 1
        
        # Auto-regex parameters
        'regex_ins_rate': 10.0,  # %
        'regex_del_rate': 10.0,  # %
        'ignore_single_const': False,
        
        # Quality
        'min_quality_score': 30.0,
        
        # Parsing
        'parsing_threads': 4,
        'max_parse_reads': 0,  # 0 = unlimited
        
        # Multi-tag matching
        'multi_tag_error_rate': 0.2,  # 20%
        'n_weight': 'full',  # ignore, half, or full
        
        # Clustering
        'cluster_cutoff_frequency': 100,
        'max_cluster_distance': 5,
        'cluster_seed_length': 5,
        'cluster_seed_step': 1,
        'cluster_merge_threshold': 0.05,
        'threads_for_clustering': 64,
        'auto_merge_substrings': True,
        'indel_prob': '0.0,0.0',
        
        # Spike-ins
        'spikein_merge_threshold': 0,
        'spikein_merge_distance': 0,
        'spike_in_barcodes': [],  # Deprecated: use forward_spikein/reverse_spikein
        'forward_spikein': [],  # List of forward spike-in barcode sequences
        'reverse_spikein': [],  # List of reverse spike-in barcode sequences
        
        # Sorting
        'sorted_barcode_threshold': 10,
        
        # Sample IDs (generated from multi-tag combinations)
        'sample_ids': [],
    }
