"""
Distance metrics: Hamming and Levenshtein distances

Ported from Parser.cs static methods
"""

from typing import Optional
from enum import Enum


class NWeights(Enum):
    """How to handle N bases in distance calculations"""
    IGNORE = "ignore"  # N counts as zero mismatches
    HALF = "half"      # N counts as 0.5 mismatches  
    FULL = "full"      # N counts as one mismatch


def hamming_distance(
    seq1: str, 
    seq2: str, 
    max_dist: int = 999999, 
    n_weight: NWeights = NWeights.FULL
) -> int:
    """Calculate Hamming distance between two sequences
    
    Assumes seq1.length <= seq2.length, returns max_dist if seq1 is longer.
    
    Args:
        seq1: First sequence (should be shorter or equal length)
        seq2: Second sequence
        max_dist: Maximum distance to compute (early exit optimization)
        n_weight: How to handle N bases (IGNORE/HALF/FULL)
        
    Returns:
        Hamming distance (number of mismatches)
    """
    if seq1 == seq2:
        return 0
    
    if len(seq1) > len(seq2):
        return max_dist
    
    if n_weight == NWeights.IGNORE:
        mismatches = 0
        for i in range(len(seq1)):
            if seq1[i] != 'N' and seq2[i] != 'N':
                if seq1[i] != seq2[i]:
                    mismatches += 1
            if mismatches >= max_dist:
                break
        return mismatches
    
    elif n_weight == NWeights.HALF:
        mismatches = 0.0
        for i in range(len(seq1)):
            if seq1[i] != 'N' and seq2[i] != 'N':
                if seq1[i] != seq2[i]:
                    mismatches += 1.0
            else:
                mismatches += 0.5
            if mismatches >= max_dist:
                break
        return int(round(mismatches))
    
    else:  # NWeights.FULL
        mismatches = 0
        for i in range(len(seq1)):
            if seq1[i] != seq2[i]:
                mismatches += 1
            if mismatches >= max_dist:
                break
        return mismatches


def levenshtein_distance(s: str, t: str) -> int:
    """Calculate Levenshtein distance between two strings
    
    Uses dynamic programming approach. Handles insertions, deletions, substitutions.
    
    Args:
        s: First string
        t: Second string
        
    Returns:
        Levenshtein distance (edit distance)
    """
    n = len(s)
    m = len(t)
    
    if n == 0:
        return m
    if m == 0:
        return n
    
    # Initialize matrix
    d = [[0] * (m + 1) for _ in range(n + 1)]
    
    for i in range(n + 1):
        d[i][0] = i
    for j in range(m + 1):
        d[0][j] = j
    
    # Compute distances
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            cost = 0 if s[i-1] == t[j-1] else 1
            d[i][j] = min(
                d[i-1][j] + 1,      # deletion
                d[i][j-1] + 1,      # insertion
                d[i-1][j-1] + cost  # substitution
            )
    
    return d[n][m]
