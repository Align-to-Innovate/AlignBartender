"""
BarcodeSorter: Sort barcodes by sample and apply UMI-based de-jackpotting

Ported from BarcodeSorter/Sorter.cs
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Tuple, Any, Optional
import logging


class Sorter:
    """Barcode sorting and de-duplication operations
    
    Pairs forward/reverse barcodes, de-jackpots using UMI tags,
    and organizes counts by sample.
    """
    
    def __init__(self, config: Dict[str, Any], logger: Optional[logging.Logger] = None):
        """Initialize sorter with configuration
        
        Args:
            config: Configuration dictionary
            logger: Optional logger instance
        """
        self.config = config
        self.logger = logger or logging.getLogger(__name__)
        
        # File paths
        output_dir = config.get('output_directory', '')
        label = config.get('output_file_label', 'output')
        
        self.output_prefix = str(Path(output_dir) / label)
        
        # Input files - prefer merged files if they exist (like C# does)
        # Merged files combine length variants and have more accurate cluster assignments
        for_merged_barcode = Path(output_dir) / f'{label}_forward_merged_barcode.csv'
        rev_merged_barcode = Path(output_dir) / f'{label}_reverse_merged_barcode.csv'
        for_merged_cluster = Path(output_dir) / f'{label}_forward_merged_cluster.csv'
        rev_merged_cluster = Path(output_dir) / f'{label}_reverse_merged_cluster.csv'
        
        self.for_barcode_file = str(for_merged_barcode if for_merged_barcode.exists() 
                                      else Path(output_dir) / f'{label}_forward_barcode.csv')
        self.rev_barcode_file = str(rev_merged_barcode if rev_merged_barcode.exists()
                                      else Path(output_dir) / f'{label}_reverse_barcode.csv')
        self.for_cluster_file = str(for_merged_cluster if for_merged_cluster.exists()
                                      else Path(output_dir) / f'{label}_forward_cluster.csv')
        self.rev_cluster_file = str(rev_merged_cluster if rev_merged_cluster.exists()
                                      else Path(output_dir) / f'{label}_reverse_cluster.csv')
        
        # Lintag files
        self.for_lintag_file = str(Path(output_dir) / f'{label}_forward_lintags.txt')
        self.rev_lintag_file = str(Path(output_dir) / f'{label}_reverse_lintags.txt')
        
        # Sample IDs
        self.sample_id_list = config.get('sample_ids', [])
        
        # Threshold for trimming
        self.sorted_barcode_threshold = config.get('sorted_barcode_threshold', 10)
        
        # Internal data structures
        self.for_barcode_dict: Dict[str, int] = {}  # seq -> barcode_id
        self.rev_barcode_dict: Dict[str, int] = {}
        self.for_center_dict: Dict[int, str] = {}   # barcode_id -> center_seq
        self.rev_center_dict: Dict[int, str] = {}
        
        # Output counts: (for_bc_id, rev_bc_id) -> {sample_id: count}
        self.output_count_dict: Dict[Tuple[int, int], Dict[str, int]] = {}
        self.raw_output_count_dict: Dict[Tuple[int, int], Dict[str, int]] = {}
    
    def sort_barcodes(self):
        """Main sorting: pair barcodes, de-jackpot via UMI, organize by sample"""
        self.logger.info("*" * 45)
        self.logger.info("Sorting and de-jackpotting barcodes")
        
        # Load lookup dictionaries
        self._make_barcode_dictionary(forward=True)
        self._make_barcode_dictionary(forward=False)
        
        # Create sample-specific temporary files
        sample_dir = Path(f"{self.output_prefix}_samples")
        sample_dir.mkdir(exist_ok=True)
        
        # First pass: sort into sample files
        count, not_found = self._sort_to_sample_files(sample_dir)
        
        # Second pass: de-jackpot and count
        dedupl_count, _ = self._count_and_dejackpot(sample_dir)
        
        # Write output files
        self._write_output_files()
        
        # Log statistics
        dedup_pct = 100.0 * dedupl_count / count if count > 0 else 0
        self.logger.info(f"Read pairs before de-jackpotting: {count:,}")
        self.logger.info(f"Read pairs after de-jackpotting: {dedupl_count:,} ({dedup_pct:.2f}%)")
        self.logger.info(f"Distinct barcode pairs: {len(self.output_count_dict):,}")
        self.logger.info(f"Not found in lookup: {not_found:,}")
        self.logger.info("*" * 45)
    
    def _make_barcode_dictionary(self, forward: bool):
        """Load barcode and cluster CSV files into lookup dictionaries"""
        barcode_file = self.for_barcode_file if forward else self.rev_barcode_file
        cluster_file = self.for_cluster_file if forward else self.rev_cluster_file
        
        self.logger.info(f"Loading {'forward' if forward else 'reverse'} barcode file: {barcode_file}")
        
        barcode_dict = {}
        center_dict = {}
        
        # Load barcode.csv: seq, frequency, cluster_id
        with open(barcode_file) as f:
            next(f)  # Skip header
            for line in f:
                parts = [p.strip() for p in line.strip().split(',')]
                if len(parts) >= 3:
                    seq = parts[0]
                    cluster_id = int(parts[2])
                    barcode_dict[seq] = cluster_id
        
        # Load cluster.csv: cluster_id, center, ...
        with open(cluster_file) as f:
            next(f)  # Skip header
            for line in f:
                parts = [p.strip() for p in line.strip().split(',')]
                if len(parts) >= 2:
                    cluster_id = int(parts[0])
                    center = parts[1]
                    center_dict[cluster_id] = center
        
        if forward:
            self.for_barcode_dict = barcode_dict
            self.for_center_dict = center_dict
        else:
            self.rev_barcode_dict = barcode_dict
            self.rev_center_dict = center_dict
    
    def _sort_to_sample_files(self, sample_dir: Path) -> Tuple[int, int]:
        """Sort lintag files into sample-specific files"""
        self.logger.info("Sorting into sample-specific files")
        
        sample_files = {s: open(sample_dir / f"{s}.txt", 'w') for s in self.sample_id_list}
        count = 0
        not_found = 0
        
        try:
            with open(self.for_lintag_file) as for_f, open(self.rev_lintag_file) as rev_f:
                for for_line, rev_line in zip(for_f, rev_f):
                    for_parts = for_line.strip().split(',')
                    rev_parts = rev_line.strip().split(',')
                    
                    if len(for_parts) < 2 or len(rev_parts) < 2:
                        continue
                    
                    for_seq = for_parts[0].strip()
                    rev_seq = rev_parts[0].strip()
                    sample_umi = for_parts[1].strip()
                    
                    # Verify match
                    if sample_umi != rev_parts[1].strip():
                        raise ValueError(f"Sample+UMI mismatch at line {count}")
                    
                    # Lookup cluster IDs
                    for_bc_id = self.for_barcode_dict.get(for_seq)
                    rev_bc_id = self.rev_barcode_dict.get(rev_seq)
                    
                    if for_bc_id is None or rev_bc_id is None:
                        not_found += 1
                        continue
                    
                    sample_id = sample_umi.split('_')[0]
                    
                    if sample_id in sample_files:
                        sample_files[sample_id].write(f"{for_bc_id},{rev_bc_id},{sample_umi}\n")
                        count += 1
                    
                    if count % 10000000 == 0 and count > 0:
                        self.logger.info(f"  Processed {count:,} pairs")
        finally:
            for f in sample_files.values():
                f.close()
        
        return count, not_found
    
    def _count_and_dejackpot(self, sample_dir: Path) -> Tuple[int, int]:
        """Count unique UMIs per barcode pair per sample"""
        self.logger.info("Counting and de-jackpotting by sample")
        
        self.output_count_dict = {}
        self.raw_output_count_dict = {}
        dedupl_count = 0
        raw_count = 0
        
        for sample_id in self.sample_id_list:
            bc_umi_sets = {}    # (for_bc, rev_bc) -> set(UMIs)
            bc_raw_counts = {}  # (for_bc, rev_bc) -> raw_count
            
            with open(sample_dir / f"{sample_id}.txt") as f:
                for line in f:
                    parts = line.strip().split(',')
                    if len(parts) < 3:
                        continue
                    
                    for_bc = int(parts[0])
                    rev_bc = int(parts[1])
                    umi = parts[2]
                    key = (for_bc, rev_bc)
                    
                    if key not in bc_umi_sets:
                        bc_umi_sets[key] = set()
                        bc_raw_counts[key] = 0
                    
                    if umi not in bc_umi_sets[key]:
                        bc_umi_sets[key].add(umi)
                        dedupl_count += 1
                    
                    bc_raw_counts[key] += 1
                    raw_count += 1
            
            # Store in global dicts
            for key, umi_set in bc_umi_sets.items():
                if key not in self.output_count_dict:
                    self.output_count_dict[key] = {}
                    self.raw_output_count_dict[key] = {}
                
                self.output_count_dict[key][sample_id] = len(umi_set)
                self.raw_output_count_dict[key][sample_id] = bc_raw_counts[key]
        
        return dedupl_count, raw_count
    
    def _write_output_files(self):
        """Write sorted count CSV files with chimera detection"""
        # De-jackpotted counts
        sorted_file = f"{self.output_prefix}.sorted_counts.csv"
        self.logger.info(f"Writing de-jackpotted counts: {sorted_file}")
        self._write_count_matrix(sorted_file, self.output_count_dict)
        
        # Add chimera columns immediately
        chimera_count = self._flag_possible_chimeras(sorted_file)
        self.logger.info(f"Identified {chimera_count} possible chimeras in de-jackpotted counts")
        
        # Raw counts
        raw_file = f"{self.output_prefix}.raw_sorted_counts.csv"
        self.logger.info(f"Writing raw counts: {raw_file}")
        self._write_count_matrix(raw_file, self.raw_output_count_dict)
        
        # Add chimera columns
        raw_chimera_count = self._flag_possible_chimeras(raw_file)
        self.logger.info(f"Identified {raw_chimera_count} possible chimeras in raw counts")
    
    def _write_count_matrix(self, filename: str, count_dict: Dict):
        """Write count dictionary to CSV matrix"""
        with open(filename, 'w') as f:
            # Header
            f.write("forward_BC, reverse_BC")
            for sample in self.sample_id_list:
                f.write(f", {sample}")
            f.write(", total_counts\n")
            
            # Data rows
            for (for_bc, rev_bc), sample_counts in count_dict.items():
                for_center = self.for_center_dict.get(for_bc, "")
                rev_center = self.rev_center_dict.get(rev_bc, "")
                
                f.write(f"{for_center}, {rev_center}")
                
                total = 0
                for sample in self.sample_id_list:
                    count = sample_counts.get(sample, 0)
                    f.write(f", {count}")
                    total += count
                
                f.write(f", {total}\n")
    
    def threshold_sorted_barcodes(self, threshold: Optional[int] = None):
        """Filter low-count barcodes (chimera columns already added during sorting)"""
        if threshold is not None:
            self.sorted_barcode_threshold = threshold
        
        self.logger.info("*" * 45)
        self.logger.info(f"Trimming barcodes below threshold: {self.sorted_barcode_threshold}")
        
        # Trim de-jackpotted counts
        in_file = f'{self.output_prefix}.sorted_counts.csv'
        out_file = f'{self.output_prefix}.trimmed_sorted_counts.csv'
        self._trim_count_file(in_file, out_file)
        
        # Trim raw counts
        raw_in = f'{self.output_prefix}.raw_sorted_counts.csv'
        raw_out = f'{self.output_prefix}.trimmed_raw_sorted_counts.csv'
        self._trim_count_file(raw_in, raw_out)
        
        self.logger.info("*" * 45)
    
    def _trim_count_file(self, in_file: str, out_file: str):
        """Filter rows below threshold"""
        self.logger.info(f"Trimming {in_file} -> {out_file}")
        
        line_count = 0
        output_count = 0
        
        with open(in_file) as f_in, open(out_file, 'w') as f_out:
            header = f_in.readline()
            f_out.write(header)
            
            # Find the total_counts column index
            header_parts = [h.strip() for h in header.strip().split(',')]
            try:
                total_counts_idx = header_parts.index('total_counts')
            except ValueError:
                self.logger.error("'total_counts' column not found in header!")
                raise ValueError("Missing 'total_counts' column in sorted counts file")
            
            for line in f_in:
                line_count += 1
                parts = [p.strip() for p in line.strip().split(',')]
                
                if not parts:
                    continue
                
                # Get total_counts by column name
                try:
                    total = int(parts[total_counts_idx])
                except (ValueError, IndexError):
                    continue
                
                if total >= self.sorted_barcode_threshold:
                    f_out.write(line)
                    output_count += 1
        
        self.logger.info(f"  Input: {line_count:,} rows, Output: {output_count:,} rows")
    
    def _flag_possible_chimeras(self, filename: str) -> int:
        """Mark potential chimeric barcodes using parent barcode detection
        
        A barcode is flagged as a possible chimera if:
        1. A more abundant barcode exists with the same forward barcode (forward parent)
        2. A more abundant barcode exists with the same reverse barcode (reverse parent)
        3. Both parents exist (chimera = forward parent + reverse parent recombination)
        """
        self.logger.info(f"Marking chimeras in {filename}")
        
        # Read file
        with open(filename) as f:
            lines = f.readlines()
        
        if len(lines) < 2:
            return 0
        
        header = lines[0].strip()
        data_lines = [line.strip() for line in lines[1:]]
        
        # Parse data into list of tuples: (forward_BC, reverse_BC, total_count, original_line)
        barcode_data = []
        for line in data_lines:
            parts = [p.strip() for p in line.split(',')]
            if len(parts) < 3:
                continue
            
            forward_bc = parts[0]
            reverse_bc = parts[1]
            try:
                total_count = int(parts[-1])  # Last column is total_counts
            except (ValueError, IndexError):
                total_count = 0
            
            barcode_data.append((forward_bc, reverse_bc, total_count, line))
        
        # Sort by total count (descending) - most abundant first
        barcode_data.sort(key=lambda x: x[2], reverse=True)
        
        # Build list of barcodes with their counts for parent lookup
        forward_bc_counts = [(bc[0], bc[2]) for bc in barcode_data]
        reverse_bc_counts = [(bc[1], bc[2]) for bc in barcode_data]
        
        # Detect chimeras
        chimera_count = 0
        output_lines = []
        
        # First barcode can't be a chimera (most abundant)
        if barcode_data:
            line = barcode_data[0][3]
            output_lines.append(f"{line}, False, 0")
        
        # Check each subsequent barcode for possible parents
        for i in range(1, len(barcode_data)):
            forward_bc, reverse_bc, total_count, line = barcode_data[i]
            
            # Search for parents among more abundant barcodes (indices 0 to i-1)
            forward_parent_count = 0
            reverse_parent_count = 0
            
            for j in range(i):
                parent_forward_bc, parent_forward_count = forward_bc_counts[j]
                parent_reverse_bc, _ = reverse_bc_counts[j]
                parent_reverse_count = reverse_bc_counts[j][1]
                
                # Check for forward parent (same forward BC, higher count)
                if forward_parent_count == 0 and forward_bc == parent_forward_bc:
                    forward_parent_count = parent_forward_count
                
                # Check for reverse parent (same reverse BC, higher count)
                if reverse_parent_count == 0 and reverse_bc == parent_reverse_bc:
                    reverse_parent_count = parent_reverse_count
                
                # Stop if both parents found
                if forward_parent_count > 0 and reverse_parent_count > 0:
                    break
            
            # Mark as chimera if both parents exist
            is_chimera = (forward_parent_count > 0) and (reverse_parent_count > 0)
            
            # Calculate geometric mean of parent counts
            if is_chimera:
                import math
                geo_mean = math.sqrt(forward_parent_count * reverse_parent_count)
                chimera_count += 1
            else:
                geo_mean = 0
            
            output_lines.append(f"{line}, {is_chimera}, {geo_mean}")
        
        # Write back with new columns
        new_header = f"{header}, possibleChimera, parent_geo_mean"
        with open(filename, 'w') as f:
            f.write(new_header + '\n')
            for line in output_lines:
                f.write(line + '\n')
        
        return chimera_count
    

