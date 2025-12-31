"""
BarcodeParser: Extract barcodes from FASTQ files

Ported from BarcodeParser/Parser.cs
"""
from __future__ import annotations

import gzip
import logging
import re
import threading
from typing import Dict, Tuple, Optional, Generator, Any, List
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from enum import Enum


class NWeights(Enum):
    """How to handle N bases in distance calculations"""
    IGNORE = "ignore"  # N counts as zero mismatches
    HALF = "half"      # N counts as 0.5 mismatches
    FULL = "full"      # N counts as one mismatch


def _process_batch_worker(batch_sequences: list, args: dict) -> list:
    """Process a batch of sequences in a worker process
    
    This must be a module-level function (not a method) to be pickle-able
    for multiprocessing. Processes sequences independently without shared state.
    
    Args:
        batch_sequences: List of (for_seq, rev_seq, for_qual, rev_qual, count) tuples
        args: Dictionary with processing parameters:
            - for_umi_len, rev_umi_len, max_for_len, max_rev_len
            - for_multi_tags, rev_multi_tags, multi_tag_id_dict
            - for_lintag_regex, rev_lintag_regex (as strings)
            - min_quality, n_weight
    
    Returns:
        List of result dictionaries for each sequence
    """
    from .utils.distances import hamming_distance
    
    # Compile regexes in this process
    for_lintag_regex = re.compile(args['for_lintag_regex']) if args['for_lintag_regex'] else None
    rev_lintag_regex = re.compile(args['rev_lintag_regex']) if args['rev_lintag_regex'] else None
    
    results = []
    
    for seq_data in batch_sequences:
        result = _process_single_sequence(
            seq_data,
            args,
            for_lintag_regex,
            rev_lintag_regex,
            hamming_distance
        )
        results.append(result)
    
    return results


def _process_single_sequence(seq_data, args, for_regex, rev_regex, hamming_fn):
    """Process a single sequence (helper for batch worker)"""
    from .utils.distances import NWeights
    
    for_seq, rev_seq, for_qual, rev_qual, _ = seq_data
    
    # Truncate to max useful length
    for_seq = for_seq[:args['max_for_len']]
    rev_seq = rev_seq[:args['max_rev_len']]
    for_qual = for_qual[:args['max_for_len']]
    rev_qual = rev_qual[:args['max_rev_len']]
    
    # Extract UMIs
    for_umi = for_seq[:args['for_umi_len']]
    rev_umi = rev_seq[:args['rev_umi_len']]
    
    # Find best matching multi-tags
    for_multi_seq = for_seq[args['for_umi_len']:args['for_umi_len'] + 20]
    rev_multi_seq = rev_seq[args['rev_umi_len']:args['rev_umi_len'] + 20]
    
    for_match = _best_match_multi_tag(
        for_multi_seq,
        args['for_multi_tags'],
        hamming_fn,
        args['n_weight'],
        args['multi_tag_max_dist']
    )
    
    rev_match = _best_match_multi_tag(
        rev_multi_seq,
        args['rev_multi_tags'],
        hamming_fn,
        args['n_weight'],
        args['multi_tag_max_dist']
    )
    
    if not for_match or not rev_match:
        return None
    
    # Look up sample ID
    key = f"{for_match}_{rev_match}"
    sample_id_base = args['multi_tag_id_dict'].get(key)
    valid_sample = sample_id_base is not None
    
    if not valid_sample:
        return {
            'multi_tag_match': True,
            'valid_sample': False,
            'quality_ok': False,
            'for_lintag': None,
            'sample_id': None,
            'sample_key': None
        }
    
    sample_id = f"{sample_id_base}_{for_umi}_{rev_umi}"
    
    # Check quality scores
    lintag_start = 30
    for_lintag_qual = for_qual[lintag_start:]
    rev_lintag_qual = rev_qual[lintag_start:]
    
    for_mean_q = _mean_quality(for_lintag_qual)
    rev_mean_q = _mean_quality(rev_lintag_qual)
    
    quality_ok = for_mean_q >= args['min_quality'] and rev_mean_q >= args['min_quality']
    
    if not quality_ok:
        return {
            'multi_tag_match': True,
            'valid_sample': True,
            'quality_ok': False,
            'for_lintag': None,
            'sample_id': None,
            'sample_key': sample_id_base
        }
    
    # Extract lineage tags with regex
    for_lintag = None
    rev_lintag = None
    
    if for_regex:
        match = for_regex.search(for_seq)
        if match:
            for_lintag = match.group(1) if match.lastindex else match.group(0)
    
    if rev_regex:
        match = rev_regex.search(rev_seq)
        if match:
            rev_lintag = match.group(1) if match.lastindex else match.group(0)
    
    if not for_lintag or not rev_lintag:
        return {
            'multi_tag_match': True,
            'valid_sample': True,
            'quality_ok': True,
            'for_lintag': None,
            'sample_id': None,
            'sample_key': sample_id_base
        }
    
    return {
        'multi_tag_match': True,
        'valid_sample': True,
        'quality_ok': True,
        'for_lintag': for_lintag,
        'rev_lintag': rev_lintag,
        'sample_id': sample_id,
        'sample_key': sample_id_base
    }


def _best_match_multi_tag(seq, tag_list, hamming_fn, n_weight, max_dist):
    """Find best matching multi-tag (helper for batch worker)
    
    Args:
        seq: Sequence to match
        tag_list: List of multi-tag sequences
        hamming_fn: Hamming distance function
        n_weight: How to treat N bases
        max_dist: Maximum edit distance allowed (calculated from multi_tag_error_rate)
    """
    best_match = None
    best_dist = float('inf')
    
    for tag in tag_list:
        dist = hamming_fn(seq[:len(tag)], tag, max_dist=max_dist, n_weight=n_weight)
        if dist < best_dist:
            best_dist = dist
            best_match = tag
    
    return best_match if best_dist <= max_dist else None


def _mean_quality(qual_str):
    """Calculate mean quality score (helper for batch worker)"""
    if not qual_str:
        return 0
    return sum(ord(c) - 33 for c in qual_str) / len(qual_str)


class Parser:
    """Main barcode parsing engine
    
    Extracts barcodes from gzipped FASTQ files using regex patterns,
    matches sample multiplexing tags, validates quality scores.
    
    Performance Notes:
        - Currently uses ThreadPoolExecutor (GIL-limited, ~20% slower than C#)
        - TODO: Implement ProcessPoolExecutor support for true parallelism
          (would match C# performance by bypassing Python GIL)
        - Requires refactoring to batch-process sequences and collect results
          instead of writing directly to files from workers
    """
    
    def __init__(self, config: Dict[str, Any], logger: Optional[logging.Logger] = None):
        """Initialize parser with configuration
        
        Args:
            config: Configuration dictionary
            logger: Optional logger instance (creates one if None)
        """
        self.config = config
        self.logger = logger or logging.getLogger(__name__)
        
        # Extract config parameters
        self.write_directory = config.get('output_directory', '')
        self.read_directory = config.get('input_directory', '')
        self.output_file_label = config.get('output_file_label', 'output')
        
        self.for_fastq_file_list = config.get('forward_fastq_files', [])
        self.rev_fastq_file_list = config.get('reverse_fastq_files', [])
        
        # UMI tags
        self.for_umi_tag_len = config.get('forward_umi_length', [8])
        self.rev_umi_tag_len = config.get('reverse_umi_length', [8])
        
        # Multi-tags
        self.for_multi_tag_list = self._parse_multi_tags(config.get('forward_multi_tags', []))
        self.rev_multi_tag_list = self._parse_multi_tags(config.get('reverse_multi_tags', []))
        
        # Flanking sequences
        self.for_multi_flank_str = config.get('forward_multi_flank', '')
        self.rev_multi_flank_str = config.get('reverse_multi_flank', '')
        
        # Lineage tags
        self.for_lintag_length = config.get('forward_lintag_length', [35, 37, 41])
        self.rev_lintag_length = config.get('reverse_lintag_length', [35, 37, 41])
        self.for_lintag_regex_str = config.get('forward_lintag_regex', '')
        self.rev_lintag_regex_str = config.get('reverse_lintag_regex', '')
        
        # Quality parameters
        self.min_qs = config.get('min_quality_score', 30.0)
        
        # Threading/Processing
        self.parsing_threads = config.get('parsing_threads', )
        self.use_multiprocessing = config.get('use_multiprocessing', False)  # Disabled by default (requires more work)
        self.batch_size = config.get('batch_size', 10000)  # Process reads in batches (for future multiprocessing)
        
        # Multi-tag matching
        self.multi_tag_error_rate = config.get('multi_tag_error_rate', 0.2)
        self.n_weight = NWeights(config.get('n_weight', 'full'))
        
        # Calculate max_dist for multi-tag matching based on error rate
        # Multi-tags are typically 10 bases, so 30% error rate = 3 edits max
        avg_tag_len = 10  # Default assumption
        if self.for_multi_tag_list:
            avg_tag_len = sum(len(t) for t in self.for_multi_tag_list) / len(self.for_multi_tag_list)
        self.multi_tag_max_dist = int(avg_tag_len * self.multi_tag_error_rate / 100.0)
        
        # Internal dictionaries
        self.multi_tag_id_dict: Dict[str, str] = {}
        self.sample_count_dict: Dict[str, int] = {}
        self.sample_qual_count_dict: Dict[str, int] = {}
        
        # Locks for thread safety
        self.file_lock = threading.Lock()
        self.counter_lock = threading.Lock()
        
        # Output file paths
        self.for_lintag_out_file = ''
        self.rev_lintag_out_file = ''
    
    def _parse_multi_tags(self, tags: list[Any]) -> list[str]:
        """Parse multi-tag configuration into list of sequences"""
        sequences = []
        for tag in tags:
            if isinstance(tag, dict) and 'sequence' in tag:
                sequences.append(tag['sequence'])
            elif isinstance(tag, str):
                # Handle "SEQUENCE, ID" format - extract just the sequence
                if ',' in tag:
                    sequence = tag.split(',', 1)[0].strip()
                    sequences.append(sequence)
                else:
                    sequences.append(tag)
        return sequences
    
    def parse_double_barcodes(self, num_reads: Optional[int] = None):
        """Main parsing method - extracts barcodes from paired FASTQ files
        
        Args:
            num_reads: Maximum number of reads to process (None = unlimited)
        """
        from datetime import datetime
        from concurrent.futures import ThreadPoolExecutor
        import os
        
        start_time = datetime.now()
        
        self.logger.info("*" * 45)
        self.logger.info("Running Parser for Double Barcodes")
        self.logger.info(f"Number of threads: {self.parsing_threads}")
        self.logger.info(f"Multi-tag max distance: {self.multi_tag_max_dist} edits (from {self.multi_tag_error_rate}% error rate)")
        self.logger.info(f"Parser started: {start_time}")
        self.logger.info("")
        
        # Build multi-tag ID dictionary from config
        self._build_multi_tag_id_dict()
        
        # Log multi-tags
        self.logger.info("Forward Multiplexing Tags:")
        for tag in self.for_multi_tag_list:
            self.logger.info(f"    {tag}")
        self.logger.info("Reverse Multiplexing Tags:")
        for tag in self.rev_multi_tag_list:
            self.logger.info(f"    {tag}")
        self.logger.info("")
        
        # Setup output files
        os.makedirs(self.write_directory, exist_ok=True)
        
        self.for_lintag_out_file = os.path.join(
            self.write_directory, f"{self.output_file_label}_forward_lintags.txt"
        )
        self.rev_lintag_out_file = os.path.join(
            self.write_directory, f"{self.output_file_label}_reverse_lintags.txt"
        )
        
        # Compile regex patterns
        self._compile_regex_patterns()
        
        # Calculate length parameters
        for_umi_len_use = self.for_umi_tag_len[-1] if self.for_umi_tag_len else 8
        rev_umi_len_use = self.rev_umi_tag_len[-1] if self.rev_umi_tag_len else 8
        
        # Maximum useful sequence read length
        max_for_seq_len = (for_umi_len_use + 
                          max(len(t) for t in self.for_multi_tag_list) + 
                          self.for_lintag_length[-1] + 50)  # 50 for flanks/spacers
        max_rev_seq_len = (rev_umi_len_use + 
                          max(len(t) for t in self.rev_multi_tag_list) + 
                          self.rev_lintag_length[-1] + 50)
        
        # Statistics counters
        stats = {
            'total': 0,
            'multi_tag_matching': 0,
            'valid_sample': 0,
            'quality': 0,
            'lineage_tag': 0
        }
        
        # Open output files
        with open(self.for_lintag_out_file, 'w') as for_writer, \
             open(self.rev_lintag_out_file, 'w') as rev_writer:
            
            # Prepare file paths
            for_files = [os.path.join(self.read_directory, f) for f in self.for_fastq_file_list]
            rev_files = [os.path.join(self.read_directory, f) for f in self.rev_fastq_file_list]
            
            # Process sequences
            self.logger.info("Processing FASTQ files...")
            
            seq_generator = self.get_next_sequences_from_gzip(for_files, rev_files, num_reads)
            
            if self.use_multiprocessing:
                self.logger.info(f"Using multiprocessing with {self.parsing_threads} workers")
                self._process_with_multiprocessing_streaming(
                    seq_generator, 
                    for_umi_len_use, 
                    rev_umi_len_use, 
                    max_for_seq_len, 
                    max_rev_seq_len,
                    for_writer,
                    rev_writer,
                    stats
                )
            else:
                self.logger.info(f"Using multithreading with {self.parsing_threads} workers")
                self._process_with_threading_streaming(
                    seq_generator,
                    for_umi_len_use,
                    rev_umi_len_use,
                    max_for_seq_len,
                    max_rev_seq_len,
                    for_writer,
                    rev_writer,
                    stats
                )
        
        # Log statistics
        end_time = datetime.now()
        self.logger.info("")
        self.logger.info("=" * 45)
        
        if stats['total'] > 0:
            pct = stats['multi_tag_matching'] / stats['total'] * 100
            self.logger.info(f"{stats['multi_tag_matching']} out of {stats['total']} reads "
                           f"match both multi-tags ({pct:.2f}%)")
            
            if stats['multi_tag_matching'] > 0:
                pct = stats['valid_sample'] / stats['multi_tag_matching'] * 100
                self.logger.info(f"{stats['valid_sample']} mapped to valid samples ({pct:.2f}%)")
                
                # Per-sample stats
                for sample_id, count in self.sample_count_dict.items():
                    if count > 0:
                        pct = count / stats['valid_sample'] * 100
                        self.logger.info(f"    {sample_id}: {count} reads ({pct:.2f}%)")
                
                pct = stats['quality'] / stats['multi_tag_matching'] * 100
                self.logger.info(f"{stats['quality']} passed quality filter ({pct:.2f}%)")
                
            pct = stats['lineage_tag'] / stats['total'] * 100
            self.logger.info(f"{stats['lineage_tag']} valid barcode reads ({pct:.2f}%)")
        
        self.logger.info("")
        self.logger.info(f"Parser finished: {end_time}")
        self.logger.info(f"Elapsed time: {end_time - start_time}")
        self.logger.info("*" * 45)
    
    def _process_with_threading_streaming(
        self,
        seq_generator,
        for_umi_len: int,
        rev_umi_len: int,
        max_for_len: int,
        max_rev_len: int,
        for_writer,
        rev_writer,
        stats: dict
    ):
        """Process sequences using ThreadPoolExecutor - streaming version (writes results immediately)"""
        with ThreadPoolExecutor(max_workers=self.parsing_threads) as executor:
            futures = []
            
            for seq_data in seq_generator:
                future = executor.submit(
                    self._process_sequence,
                    seq_data,
                    for_umi_len,
                    rev_umi_len,
                    max_for_len,
                    max_rev_len
                )
                futures.append(future)
                
                # Show progress every 10M reads to reduce disk I/O
                count = seq_data[4]
                if count % 10000000 == 0:
                    self.logger.info(f"Processed {count:,} reads...")
            
            # Write results as they complete (streaming)
            for future in futures:
                result = future.result()
                self._write_result(result, for_writer, rev_writer, stats)
    
    def _process_with_multiprocessing_streaming(
        self,
        seq_generator,
        for_umi_len: int,
        rev_umi_len: int,
        max_for_len: int,
        max_rev_len: int,
        for_writer,
        rev_writer,
        stats: dict
    ):
        """Process sequences using ProcessPoolExecutor - streaming version (writes results immediately)"""
        batch = []
        
        # Prepare batch args that can be pickled
        batch_args = {
            'for_umi_len': for_umi_len,
            'rev_umi_len': rev_umi_len,
            'max_for_len': max_for_len,
            'max_rev_len': max_rev_len,
            'for_multi_tags': self.for_multi_tag_list,
            'rev_multi_tags': self.rev_multi_tag_list,
            'multi_tag_id_dict': self.multi_tag_id_dict,
            'for_lintag_regex': self.for_lintag_regex_str,
            'rev_lintag_regex': self.rev_lintag_regex_str,
            'min_quality': self.min_qs,
            'n_weight': self.n_weight,
            'multi_tag_max_dist': self.multi_tag_max_dist
        }
        
        with ProcessPoolExecutor(max_workers=self.parsing_threads) as executor:
            futures = []
            count = 0
            batches_written = 0
            
            for seq_data in seq_generator:
                batch.append(seq_data)
                count = seq_data[4]
                
                # Process in batches to reduce overhead
                if len(batch) >= self.batch_size:
                    future = executor.submit(_process_batch_worker, batch, batch_args)
                    futures.append(future)
                    batch = []
                    
                    # Write completed batches immediately to keep memory low
                    # Check if any futures are done
                    while futures and futures[0].done():
                        completed_future = futures.pop(0)
                        batch_results = completed_future.result()
                        for result in batch_results:
                            self._write_result(result, for_writer, rev_writer, stats)
                        batches_written += 1
                        
                        if batches_written % 1000 == 0:
                            self.logger.info(f"Written {batches_written} batches, submitted {count:,} reads...")
                    
                    # Log every 10M reads to reduce disk I/O
                    if count % 10000000 == 0:
                        self.logger.info(f"Submitted {count:,} reads for processing...")
            
            # Submit remaining batch
            if batch:
                future = executor.submit(_process_batch_worker, batch, batch_args)
                futures.append(future)
            
            # Write all remaining results
            self.logger.info(f"Writing final {len(futures)} batches...")
            for future in futures:
                batch_results = future.result()
                for result in batch_results:
                    self._write_result(result, for_writer, rev_writer, stats)
                batches_written += 1
                
                if batches_written % 1000 == 0:
                    self.logger.info(f"Written {batches_written} batches...")
    
    def _write_result(self, result, for_writer, rev_writer, stats: dict):
        """Write a single result to files and update statistics"""
        if result:
            if result['for_lintag']:
                for_writer.write(f"{result['for_lintag']},{result['sample_id']}\n")
                rev_writer.write(f"{result['rev_lintag']},{result['sample_id']}\n")
            
            stats['total'] += 1
            if result['multi_tag_match']:
                stats['multi_tag_matching'] += 1
            if result['valid_sample']:
                stats['valid_sample'] += 1
                if result['sample_key'] in self.sample_count_dict:
                    self.sample_count_dict[result['sample_key']] += 1
            if result['quality_ok']:
                stats['quality'] += 1
                if result['sample_key'] in self.sample_qual_count_dict:
                    self.sample_qual_count_dict[result['sample_key']] += 1
            if result['for_lintag']:
                stats['lineage_tag'] += 1
        else:
            stats['total'] += 1
    
    @staticmethod
    def get_next_sequences_from_gzip(
        forward_files: list[str], 
        reverse_files: list[str], 
        num_reads: Optional[int] = None
    ) -> Generator[Tuple[str, str, str, str, int], None, None]:
        """Generator yielding paired FASTQ reads from gzipped files
        
        Args:
            forward_files: List of forward read FASTQ.gz files
            reverse_files: List of reverse read FASTQ.gz files  
            num_reads: Maximum reads to yield (None = unlimited)
            
        Yields:
            Tuple of (f_seq, r_seq, f_qual, r_qual, read_number)
        """
        if len(forward_files) != len(reverse_files):
            raise ValueError("Forward and reverse file lists must be same length")
        
        count = 0
        for for_file, rev_file in zip(forward_files, reverse_files):
            # Check if files are gzipped
            is_gz_for = for_file.endswith('.gz')
            is_gz_rev = rev_file.endswith('.gz')
            
            # Open files with appropriate method
            f_open = gzip.open(for_file, 'rt') if is_gz_for else open(for_file, 'r')
            r_open = gzip.open(rev_file, 'rt') if is_gz_rev else open(rev_file, 'r')
            
            with f_open as f_fq, r_open as r_fq:
                while True:
                    # Read 4 lines per sequence
                    f_id = f_fq.readline()
                    r_id = r_fq.readline()
                    
                    if not f_id or not r_id:
                        break
                    
                    count += 1
                    if num_reads and count > num_reads:
                        return
                    
                    f_seq = f_fq.readline().strip()
                    r_seq = r_fq.readline().strip()
                    
                    f_fq.readline()  # + line
                    r_fq.readline()
                    
                    f_qual = f_fq.readline().strip()
                    r_qual = r_fq.readline().strip()
                    
                    yield (f_seq, r_seq, f_qual, r_qual, count)
    
    def _build_multi_tag_id_dict(self):
        """Build dictionary mapping multi-tag pairs to sample IDs"""
        self.multi_tag_id_dict = {}
        self.sample_count_dict = {}
        self.sample_qual_count_dict = {}
        
        self._build_combinatorial_pairs()
        self._add_extra_multi_tag_pairs()
    
    def _build_combinatorial_pairs(self):
        """Build combinatorial forward×reverse multi-tag pairs"""
        for_tags = self.config.get('forward_multi_tags', [])
        rev_tags = self.config.get('reverse_multi_tags', [])
        
        for for_tag in for_tags:
            for_id, for_seq = self._extract_tag_info(for_tag)
            
            for rev_tag in rev_tags:
                rev_id, rev_seq = self._extract_tag_info(rev_tag)
                
                key = f"{for_seq}_{rev_seq}"
                sample_id = f"{for_id}{rev_id}"
                
                self._register_sample(key, sample_id)
    
    def _add_extra_multi_tag_pairs(self):
        """Add non-combinatorial multi-tag pairs"""
        extra_tags = self.config.get('extra_multi_tags', [])
        for extra in extra_tags:
            if isinstance(extra, dict):
                key = f"{extra.get('forward', '')}_{extra.get('reverse', '')}"
                sample_id = extra.get('id', '')
                self._register_sample(key, sample_id)
    
    def _extract_tag_info(self, tag):
        """Extract ID and sequence from tag entry
        
        Handles multiple formats:
        - Dict: {"sequence": "ACGT", "id": "A"}
        - String with comma: "ACGT, A" or "ACGT,A"
        - Plain string: "ACGT" (sequence only, no ID)
        """
        if isinstance(tag, dict):
            return tag.get('id', ''), tag.get('sequence', '')
        elif isinstance(tag, str) and ',' in tag:
            # Parse "SEQUENCE, ID" format
            parts = [p.strip() for p in tag.split(',', 1)]
            if len(parts) == 2:
                return parts[1], parts[0]  # Return (id, sequence)
        return '', tag
    
    def _register_sample(self, key: str, sample_id: str):
        """Register sample in dictionaries"""
        self.multi_tag_id_dict[key] = sample_id
        self.sample_count_dict[sample_id] = 0
        self.sample_qual_count_dict[sample_id] = 0
    
    def _compile_regex_patterns(self):
        """Compile regex patterns for lineage tag matching"""
        if self.for_lintag_regex_str:
            self.for_lintag_regex = re.compile(self.for_lintag_regex_str)
        if self.rev_lintag_regex_str:
            self.rev_lintag_regex = re.compile(self.rev_lintag_regex_str)
        
        self.logger.info(f"Forward lin-tag regex: {self.for_lintag_regex_str}")
        self.logger.info(f"Reverse lin-tag regex: {self.rev_lintag_regex_str}")
        self.logger.info("")
    
    def _process_sequence(
        self,
        seq_data: Tuple[str, str, str, str, int],
        for_umi_len: int,
        rev_umi_len: int,
        max_for_len: int,
        max_rev_len: int
    ) -> Optional[Dict]:
        """Process a single sequence pair
        
        Returns dict with results or None if no valid barcode found
        """
        from .utils.distances import hamming_distance
        
        for_seq, rev_seq, for_qual, rev_qual, _ = seq_data
        
        # Truncate to max useful length
        for_seq = for_seq[:max_for_len]
        rev_seq = rev_seq[:max_rev_len]
        for_qual = for_qual[:max_for_len]
        rev_qual = rev_qual[:max_rev_len]
        
        # Extract UMIs
        for_umi = for_seq[:for_umi_len]
        rev_umi = rev_seq[:rev_umi_len]
        
        # Find best matching multi-tags
        for_multi_seq = for_seq[for_umi_len:for_umi_len + 20]  # Extract region with multi-tag
        rev_multi_seq = rev_seq[rev_umi_len:rev_umi_len + 20]
        
        for_match, _ = self.best_match_multi_tag(
            for_multi_seq, 
            self.for_multi_tag_list,
            max_dist=self.multi_tag_max_dist,
            n_weight=self.n_weight
        )
        
        rev_match, _ = self.best_match_multi_tag(
            rev_multi_seq,
            self.rev_multi_tag_list,
            max_dist=self.multi_tag_max_dist,
            n_weight=self.n_weight
        )
        
        if not for_match or not rev_match:
            return None
        
        # Look up sample ID
        key = f"{for_match}_{rev_match}"
        sample_id_base = self.multi_tag_id_dict.get(key)
        valid_sample = sample_id_base is not None
        
        if not valid_sample:
            return {
                'multi_tag_match': True,
                'valid_sample': False,
                'quality_ok': False,
                'for_lintag': None,
                'sample_id': None,
                'sample_key': None
            }
        
        sample_id = f"{sample_id_base}_{for_umi}_{rev_umi}"
        
        # Check quality scores
        lintag_start = 30  # Approximate start of lineage tag region
        for_lintag_qual = for_qual[lintag_start:]
        rev_lintag_qual = rev_qual[lintag_start:]
        
        for_mean_q = self.mean_quality(for_lintag_qual)
        rev_mean_q = self.mean_quality(rev_lintag_qual)
        
        quality_ok = (for_mean_q > self.min_qs and rev_mean_q > self.min_qs)
        
        if not quality_ok:
            return {
                'multi_tag_match': True,
                'valid_sample': True,
                'quality_ok': False,
                'for_lintag': None,
                'sample_id': sample_id,
                'sample_key': sample_id_base
            }
        
        # Match lineage tag patterns
        for_lintag_match = self.for_lintag_regex.search(for_seq[lintag_start:]) if self.for_lintag_regex else None
        rev_lintag_match = self.rev_lintag_regex.search(rev_seq[lintag_start:]) if self.rev_lintag_regex else None
        
        if not (for_lintag_match and rev_lintag_match):
            return {
                'multi_tag_match': True,
                'valid_sample': True,
                'quality_ok': True,
                'for_lintag': None,
                'sample_id': sample_id,
                'sample_key': sample_id_base
            }
        
        # Extract lineage tags (remove flanking sequences)
        flank_len = self.config.get('lintag_flank_length', 5)
        for_lintag = for_lintag_match.group(0)
        rev_lintag = rev_lintag_match.group(0)
        
        if len(for_lintag) > 2 * flank_len:
            for_lintag = for_lintag[flank_len:-flank_len]
        if len(rev_lintag) > 2 * flank_len:
            rev_lintag = rev_lintag[flank_len:-flank_len]
        
        return {
            'multi_tag_match': True,
            'valid_sample': True,
            'quality_ok': True,
            'for_lintag': for_lintag,
            'rev_lintag': rev_lintag,
            'sample_id': sample_id,
            'sample_key': sample_id_base
        }
    
    @staticmethod
    def best_match_multi_tag(
        sequence: str,
        tags: list[str],
        max_dist: int = 999,
        n_weight: NWeights = NWeights.FULL,
        use_hamming: bool = True
    ) -> Tuple[str, int]:
        """Find closest matching multi-tag
        
        Args:
            sequence: Sequence to match
            tags: List of tag sequences to match against
            max_dist: Maximum distance threshold
            n_weight: How to handle N bases
            use_hamming: Use Hamming (True) or Levenshtein (False) distance
            
        Returns:
            Tuple of (best_match_tag, distance)
        """
        from .utils.distances import hamming_distance, levenshtein_distance
        
        best_match = ""
        least_mismatches = max_dist
        
        for tag in tags:
            # Try to match sequence beginning (multi-tags are at start of extracted region)
            if len(sequence) >= len(tag):
                test_seq = sequence[:len(tag)]  # Take FIRST len(tag) characters
            else:
                test_seq = sequence
            
            if test_seq == tag:
                return (tag, 0)
            
            if use_hamming:
                dist = hamming_distance(test_seq, tag, max_dist, n_weight)
            else:
                dist = levenshtein_distance(test_seq, tag)
            
            if dist < least_mismatches:
                best_match = tag
                least_mismatches = dist
        
        return (best_match, least_mismatches)
    
    @staticmethod
    def reverse_complement(sequence: str) -> str:
        """Calculate reverse complement of DNA sequence"""
        complement = str.maketrans('ATGCatgc', 'TACGtacg')
        return sequence.translate(complement)[::-1]
    
    @staticmethod
    def remove_whitespace(text: str) -> str:
        """Remove all whitespace from string"""
        return ''.join(text.split())
    
    @staticmethod
    def quality_scores(qual_string: str) -> list[int]:
        """Convert ASCII quality string to Phred scores"""
        return [ord(c) - 33 for c in qual_string]
    
    @staticmethod
    def mean_quality(qual_string: str) -> float:
        """Calculate mean Phred quality score"""
        scores = Parser.quality_scores(qual_string)
        return sum(scores) / len(scores) if scores else 0.0
