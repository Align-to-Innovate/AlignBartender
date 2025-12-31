"""
Sequence manipulation utilities

Ported from Parser.cs static methods
"""

import re
from typing import List


def reverse_complement(sequence: str) -> str:
    """Calculate reverse complement of DNA sequence
    
    Args:
        sequence: DNA sequence string
        
    Returns:
        Reverse complement
    """
    sequence = remove_whitespace(sequence)
    sequence = sequence.upper()
    
    complement = str.maketrans('ATGC', 'TACG')
    return sequence.translate(complement)[::-1]


def remove_whitespace(text: str) -> str:
    """Remove all whitespace characters from string
    
    Args:
        text: Input string
        
    Returns:
        String with whitespace removed
    """
    text = ''.join(text.split())
    text = text.replace('\n', '').replace('\r', '')
    return text


def regex_with_one_snip(seq: str, include_perfect: bool = True) -> str:
    """Generate regex pattern allowing one mismatch at any position
    
    Args:
        seq: Sequence to generate regex for
        include_perfect: Include perfect match in alternation
        
    Returns:
        Regex pattern string
    """
    if include_perfect:
        pattern = f"({seq}|"
    else:
        pattern = "("
    
    seq_chars = list(seq)
    
    # Generate all single-mismatch variants
    for i in range(len(seq_chars)):
        for j in range(len(seq_chars)):
            if i == j:
                pattern += "."
            else:
                pattern += seq_chars[j]
        pattern += "|"
    
    # Remove trailing |
    pattern = pattern.rstrip("|")
    pattern += ")"
    
    return pattern


def regex_with_two_snips(seq: str) -> str:
    """Generate regex pattern allowing two mismatches at any positions
    
    Args:
        seq: Sequence to generate regex for
        
    Returns:
        Regex pattern string
    """
    pattern = "("
    seq_chars = list(seq)
    
    # Generate all two-mismatch variants
    for i in range(len(seq_chars)):
        for k in range(i + 1, len(seq_chars)):
            for j in range(len(seq_chars)):
                if i == j or k == j:
                    pattern += "."
                else:
                    pattern += seq_chars[j]
            pattern += "|"
    
    # Remove trailing |
    pattern = pattern.rstrip("|")
    pattern += ")"
    
    return pattern
