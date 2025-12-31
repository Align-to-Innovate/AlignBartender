"""
BarcodeClusterer: Wrapper for bartender-1.1 clustering and cluster merging

Ported from BarcodeClusterer/Clusterer.cs
"""
from __future__ import annotations

import subprocess
import sys
import shutil
from pathlib import Path
from typing import Dict, Any, Optional
import logging
import pandas as pd


class Clusterer:
    """Barcode clustering and merging operations
    
    Wraps bundled bartender-1.1 tool and provides cluster merging functionality.
    """
    
    @staticmethod
    def _find_bartender_binary() -> Optional[Path]:
        """Find the bartender_single_com script
        
        Searches in order:
        1. Bundled with package (bartender-1.1/ subdirectory)
        2. System PATH
        
        Returns:
            Path to bartender_single_com or None if not found
        """
        # Try bundled version first
        package_dir = Path(__file__).parent.parent
        bundled_bartender = package_dir / 'bartender-1.1' / 'bartender_single_com'
        
        if bundled_bartender.exists() and bundled_bartender.is_file():
            return bundled_bartender
        
        # Try system PATH
        system_bartender = shutil.which('bartender_single_com')
        if system_bartender:
            return Path(system_bartender)
        
        return None
    
    def __init__(self, config: Dict[str, Any], logger: Optional[logging.Logger] = None):
        """Initialize clusterer with configuration
        
        Args:
            config: Configuration dictionary
            logger: Optional logger instance
        """
        self.config = config
        self.logger = logger or logging.getLogger(__name__)
        
        # Clustering parameters
        self.cluster_cutoff_frequency = config.get('cluster_cutoff_frequency', 100)
        self.max_cluster_distance = config.get('max_cluster_distance', 5)
        self.cluster_seed_length = config.get('cluster_seed_length', 5)
        self.cluster_seed_step = config.get('cluster_seed_step', 1)
        self.cluster_merge_threshold = config.get('cluster_merge_threshold', 0.05)
        self.threads_for_clustering = config.get('threads_for_clustering', 64)
        self.auto_merge_substrings = config.get('auto_merge_substrings', True)
        
        # Spike-in parameters
        self.spikein_merge_threshold = config.get('spikein_merge_threshold', 0)
        self.spikein_merge_distance = config.get('spikein_merge_distance', 0)
        # Support both old and new config keys
        self.spike_in_barcodes = config.get('spike_in_barcodes', [])
        self.forward_spikein = config.get('forward_spikein', [])
        self.reverse_spikein = config.get('reverse_spikein', [])
        
        # Lineage tag length
        self.lintag_length = config.get('forward_lintag_length', [37])[1]  # Use nominal
        
        # Indel probabilities
        indel_prob_str = config.get('indel_prob', '0.0,0.0')
        self.indel_prob_arr = [float(x) for x in indel_prob_str.split(',')]
    
    def cluster_barcodes(self, input_file: str, output_prefix: str, run_locally: bool = True):
        """Run bartender clustering
        
        Args:
            input_file: Path to input lintags file
            output_prefix: Prefix for output files
            run_locally: If True, attempt to run bartender locally; if False, only display command
        """
        self.logger.info("*" * 45)
        self.logger.info("Running Barcode Clustering")
        self.logger.info(f"Number of threads: {self.threads_for_clustering}")
        
        # Find bartender binary
        bartender_cmd = self._find_bartender_binary()
        
        if bartender_cmd is None:
            self.logger.error("bartender_single_com not found!")
            self.logger.error("Bartender-1.1 was not found in the package or system PATH.")
            self.logger.error("Please ensure the package was installed correctly with: pip install -e .")
            raise FileNotFoundError("bartender_single_com not found")
        
        # Convert to absolute paths
        input_path = Path(input_file).resolve()
        output_path = Path(output_prefix).resolve()
        
        # Build bartender command
        cmd = [
            str(bartender_cmd),
            '-f', str(input_path),
            '-o', str(output_path),
            '-c', str(self.cluster_cutoff_frequency),
            '-z', str(self.cluster_merge_threshold),
            '-l', str(self.cluster_seed_length),
            '-s', str(self.cluster_seed_step),
            '-t', str(self.threads_for_clustering),
            '-d', str(self.max_cluster_distance),
        ]
        
        cmd_str = ' '.join(cmd)
        self.logger.info(f"Command: {cmd_str}")
        self.logger.info("")
        
        if not run_locally:
            # Display command for external execution (AWS/Linux)
            self.logger.info("Copy and run this command externally (Linux/AWS):")
            self.logger.info(cmd_str)
            return
        
        # Run bartender locally
        try:
            self.logger.info("Running bartender clustering locally...")
            result = subprocess.run(
                cmd, 
                capture_output=True, 
                text=True, 
                check=True,
                cwd=Path(input_file).parent
            )
            
            # Log output
            if result.stdout:
                for line in result.stdout.strip().split('\n'):
                    self.logger.info(line)
            if result.stderr:
                for line in result.stderr.strip().split('\n'):
                    self.logger.warning(line)
                    
            self.logger.info("Clustering completed successfully!")
            
        except subprocess.CalledProcessError as e:
            self.logger.error(f"Clustering failed with exit code {e.returncode}")
            if e.stdout:
                self.logger.error("stdout:")
                for line in e.stdout.strip().split('\n'):
                    self.logger.error(f"  {line}")
            if e.stderr:
                self.logger.error("stderr:")
                for line in e.stderr.strip().split('\n'):
                    self.logger.error(f"  {line}")
            raise
        except Exception as e:
            self.logger.error(f"Unexpected error during clustering: {e}")
            raise
    
    def merge_different_lengths(
        self,
        output_prefix: str,
        lintag_length: int,
        indel_prob: list[float],
        auto_merge_substrings: bool = True,
        spike_in_barcodes: list[str] = None
    ):
        """Merge barcode clusters with different lengths
        
        This corrects for indel sequencing errors by merging clusters
        that differ by insertions/deletions.
        
        Args:
            output_prefix: Prefix for output files
            lintag_length: Nominal lineage tag length (including flanks)
            indel_prob: List of indel error probabilities by edit distance
            auto_merge_substrings: Whether to auto-merge substring matches
            spike_in_barcodes: Optional list of spike-in sequences (overrides config)
        """
        import pandas as pd  # noqa: PLC0415
        from .utils.distances import levenshtein_distance
        
        # Use provided spike-ins or fall back to config
        if spike_in_barcodes is not None:
            active_spike_ins = spike_in_barcodes
        else:
            active_spike_ins = self.spike_in_barcodes
        
        CLUSTER_ID = 'Cluster.ID'
        
        self.logger.info("Starting merge of different length barcodes")
        
        # Load cluster and barcode files
        cluster_df, barcode_df = self._load_cluster_files(output_prefix)
        
        # Process clusters by length
        lengths = sorted(cluster_df['barcodeLength'].unique())
        self.logger.info(f"Found barcode lengths: {lengths}")
        
        if lintag_length not in lengths:
            raise ValueError(f"Nominal length {lintag_length} not found in clusters")
        
        # Initialize with nominal length
        output_clusters = cluster_df[cluster_df['barcodeLength'] == lintag_length].copy()
        self.logger.info(f"Starting with {len(output_clusters)} clusters of nominal length {lintag_length}")
        
        # Merge other lengths
        ordered_lengths = self._get_ordered_lengths(lengths, lintag_length)
        total_merged, counts_merged, output_clusters = self._merge_all_lengths(
            cluster_df, output_clusters, barcode_df, ordered_lengths,
            indel_prob, auto_merge_substrings, levenshtein_distance, CLUSTER_ID
        )
        
        self.logger.info(f"Total: {total_merged:,} clusters merged with {counts_merged:,} read counts")
        
        # Merge spike-in barcodes if configured
        if self.spikein_merge_distance > 0 and active_spike_ins:
            output_clusters, barcode_df, spikein_merged = self._merge_spike_ins(
                cluster_df, output_clusters, barcode_df, levenshtein_distance, CLUSTER_ID, active_spike_ins
            )
            self.logger.info(f"Spike-in merging: {spikein_merged:,} clusters merged into spike-in barcodes")
        
        # Write results
        self._write_merged_files(output_prefix, output_clusters, barcode_df)
    
    def _load_cluster_files(self, output_prefix: str):
        """Load cluster and barcode CSV files"""
        import pandas as pd  # noqa: PLC0415
        
        cluster_file = f"{output_prefix}_cluster.csv"
        barcode_file = f"{output_prefix}_barcode.csv"
        
        self.logger.info(f"Loading cluster file: {cluster_file}")
        cluster_df = pd.read_csv(cluster_file)
        
        self.logger.info(f"Loading barcode file: {barcode_file}")
        barcode_df = pd.read_csv(barcode_file)
        
        cluster_df['barcodeLength'] = cluster_df['Center'].str.len()
        
        return cluster_df, barcode_df
    
    def _get_ordered_lengths(self, lengths: list[int], nominal: int) -> list[int]:
        """Get lengths ordered for merging (longer first, then shorter)"""
        max_length = max(lengths)
        min_length = min(lengths)
        
        ordered = list(range(nominal + 1, max_length + 1))
        ordered.extend(range(min_length, nominal))
        return ordered
    
    def _merge_all_lengths(
        self, cluster_df, output_clusters, barcode_df,
        ordered_lengths, indel_prob, auto_merge_substrings,
        levenshtein_distance, cluster_id_col
    ):
        """Merge clusters across all non-nominal lengths"""
        total_merged = 0
        counts_merged = 0
        
        for length in ordered_lengths:
            lengths = cluster_df['barcodeLength'].unique()
            if length not in lengths:
                continue
            
            merged, counts, output_clusters = self._merge_length_group(
                cluster_df, output_clusters, barcode_df, length,
                indel_prob, auto_merge_substrings,
                levenshtein_distance, cluster_id_col
            )
            total_merged += merged
            counts_merged += counts
        
        return total_merged, counts_merged, output_clusters
    
    def _merge_length_group(
        self, cluster_df, output_clusters, barcode_df, length,
        indel_prob, auto_merge_substrings, levenshtein_distance, cluster_id_col
    ):
        """Merge all clusters of a specific length
        
        Returns: (num_merged, counts_merged, updated_output_clusters)
        """
        import pandas as pd  # noqa: PLC0415
        
        df = cluster_df[cluster_df['barcodeLength'] == length]
        self.logger.info(f"Testing {len(df)} clusters of length {length}")
        
        num_merged = 0
        counts_merged = 0
        
        for _, row in df.iterrows():
            merged, target_id, count = self._try_merge_row(
                row, output_clusters, indel_prob,
                auto_merge_substrings, levenshtein_distance, cluster_id_col
            )
            
            if merged:
                self._apply_merge(output_clusters, barcode_df, row, target_id, cluster_id_col)
                num_merged += 1
                counts_merged += count
            else:
                # Add unmerged cluster to output - need to reassign since concat returns new DataFrame
                output_clusters = pd.concat([output_clusters, pd.DataFrame([row])], ignore_index=True)
        
        self.logger.info(f"  Merged {num_merged:,} clusters of length {length}")
        return num_merged, counts_merged, output_clusters
    
    def _try_merge_row(
        self, row, output_clusters, indel_prob,
        auto_merge_substrings, levenshtein_distance, cluster_id_col
    ):
        """Try to merge a single cluster row"""
        s1 = row['Center']
        n1 = row['time_point_1']
        id1 = row[cluster_id_col]
        
        for _, comp_row in output_clusters.iterrows():
            should_merge, target_id = self._check_merge_criteria(
                s1, n1, id1, comp_row, indel_prob,
                auto_merge_substrings, levenshtein_distance, cluster_id_col
            )
            
            if should_merge:
                return True, target_id, n1
        
        return False, None, 0
    
    def _check_merge_criteria(
        self, s1, n1, id1, comp_row, indel_prob,
        auto_merge_substrings, levenshtein_distance, cluster_id_col
    ):
        """Check if two clusters should be merged"""
        s2 = comp_row['Center']
        n2 = comp_row['time_point_1']
        id2 = comp_row[cluster_id_col]
        
        # Check substring
        if auto_merge_substrings and self._is_substring_match(s1, s2, id1, id2, n1, n2):
            return True, id2
        
        # Check Levenshtein distance
        if self._is_distance_match(s1, s2, n1, n2, id1, id2, indel_prob, levenshtein_distance):
            return True, id2
        
        return False, None
    
    def _is_substring_match(self, s1, s2, id1, id2, n1, n2):
        """Check if sequences match by substring"""
        if len(s1) < len(s2) and s1 in s2:
            self.logger.info(f"  Substring: {id1}, {s1} -> {id2}, {s2}")
            self.logger.info(f"    Merging, {n1:,} + {n2:,} = {n1 + n2:,}")
            return True
        if len(s1) > len(s2) and s2 in s1:
            self.logger.info(f"  Substring: {id1}, {s1} <- {id2}, {s2}")
            self.logger.info(f"    Merging, {n1:,} + {n2:,} = {n1 + n2:,}")
            return True
        return False
    
    def _is_distance_match(self, s1, s2, n1, n2, id1, id2, indel_prob, levenshtein_distance):
        """Check if sequences match by edit distance"""
        N1 = max(n1, n2)
        N2 = min(n1, n2)
        count_ratio = N2 / (N1 + N2)
        max_prob = max(indel_prob) if indel_prob else 0
        
        if count_ratio > max_prob:
            return False
        
        distance = abs(levenshtein_distance(s1, s2))
        
        if distance > len(indel_prob):
            return False
        
        threshold = indel_prob[distance - 1]
        self.logger.info(
            f"  Distance {distance}: {id1}, {s1} -> {id2}, {s2}, "
            f"ratio: {count_ratio:.4f}, threshold: {threshold}"
        )
        
        if count_ratio <= threshold:
            self.logger.info(f"    Merging, {n1:,} + {n2:,} = {n1 + n2:,}")
            return True
        
        return False
    
    def _apply_merge(self, output_clusters, barcode_df, row, target_id, cluster_id_col):
        """Apply merge by updating counts and cluster IDs"""
        id1 = row[cluster_id_col]
        n1 = row['time_point_1']
        
        output_clusters.loc[
            output_clusters[cluster_id_col] == target_id,
            'time_point_1'
        ] += n1
        
        barcode_df.loc[
            barcode_df[cluster_id_col] == id1,
            cluster_id_col
        ] = target_id
    
    def _merge_spike_ins(
        self, cluster_df, output_clusters, barcode_df, levenshtein_distance, cluster_id_col, spike_in_list
    ):
        """Merge clusters near spike-in barcodes
        
        Args:
            spike_in_list: List of spike-in barcode sequences to merge toward
        
        Returns: (updated_output_clusters, updated_barcode_df, num_merged)
        """
        import pandas as pd  # noqa: PLC0415
        
        self.logger.info("Testing all barcodes for merging with spike-in barcodes")
        self.logger.info(f"Spike-in merge distance: {self.spikein_merge_distance}")
        self.logger.info(f"Spike-in merge threshold: {self.spikein_merge_threshold}")
        
        # Find spike-in barcodes in cluster data
        is_spikein = cluster_df['Center'].isin(spike_in_list)
        spikein_df = cluster_df[is_spikein].copy()
        non_spikein_df = cluster_df[~is_spikein].copy()
        
        # Filter spike-ins by count threshold
        spikein_df = spikein_df[spikein_df['time_point_1'] >= self.spikein_merge_threshold]
        
        self.logger.info(f"Found {len(spikein_df)} spike-in barcodes above threshold:")
        for _, row in spikein_df.iterrows():
            spikein_id = row[cluster_id_col]
            spikein_center = row['Center']
            spikein_count = row['time_point_1']
            self.logger.info(f"  Spike-In ID: {spikein_id}; Center: {spikein_center}; Count: {spikein_count:,}")
        
        if len(spikein_df) == 0:
            self.logger.info("No spike-in barcodes found above merge threshold")
            return output_clusters, barcode_df, 0
        
        # Start new output with spike-ins
        new_output_clusters = spikein_df.copy()
        num_merged = 0
        counts_merged = 0
        
        # Test each non-spike-in cluster for merging
        for _, row in non_spikein_df.iterrows():
            bc_id = row[cluster_id_col]
            bc_center = row['Center']
            bc_count = row['time_point_1']
            was_merged = False
            
            # Check distance to each spike-in
            for _, spikein_row in spikein_df.iterrows():
                spikein_center = spikein_row['Center']
                spikein_count = spikein_row['time_point_1']
                spikein_id = spikein_row[cluster_id_col]
                
                lev_dist = abs(levenshtein_distance(bc_center, spikein_center))
                
                if bc_id != spikein_id and lev_dist <= self.spikein_merge_distance:
                    # Merge this cluster into spike-in
                    self.logger.info(
                        f"  Spike-In Merge: levDist: {lev_dist}; "
                        f"{bc_id}, {bc_center} -> {spikein_id}, {spikein_center}"
                    )
                    self.logger.info(f"    {bc_count:,} + {spikein_count:,} = {bc_count + spikein_count:,}")
                    
                    # Update counts in new_output_clusters
                    new_output_clusters.loc[
                        new_output_clusters[cluster_id_col] == spikein_id,
                        'time_point_1'
                    ] += bc_count
                    
                    # Also update in spikein_df for subsequent comparisons
                    spikein_df.loc[
                        spikein_df[cluster_id_col] == spikein_id,
                        'time_point_1'
                    ] += bc_count
                    
                    # Update barcode cluster IDs
                    barcode_df.loc[
                        barcode_df[cluster_id_col] == bc_id,
                        cluster_id_col
                    ] = spikein_id
                    
                    num_merged += 1
                    counts_merged += bc_count
                    was_merged = True
                    break  # Only merge into first matching spike-in
            
            if not was_merged:
                # Add unmerged cluster to output
                new_output_clusters = pd.concat([new_output_clusters, pd.DataFrame([row])], ignore_index=True)
        
        self.logger.info(f"Merged {num_merged:,} clusters ({counts_merged:,} read counts) into spike-in barcodes")
        
        return new_output_clusters, barcode_df, num_merged
    
    def _write_merged_files(self, output_prefix, output_clusters, barcode_df):
        """Write merged cluster and barcode CSV files"""
        merged_cluster_file = f"{output_prefix}_merged_cluster.csv"
        merged_barcode_file = f"{output_prefix}_merged_barcode.csv"
        
        output_clusters.to_csv(merged_cluster_file, index=False)
        barcode_df.to_csv(merged_barcode_file, index=False)
        
        self.logger.info(f"Wrote merged cluster file: {merged_cluster_file}")
        self.logger.info(f"Wrote merged barcode file: {merged_barcode_file}")