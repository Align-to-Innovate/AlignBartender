"""
Quality score utilities

Ported from Parser.cs quality methods
"""

from typing import List


def quality_scores(qual_string: str) -> List[int]:
    """Convert ASCII quality string to Phred scores
    
    Args:
        qual_string: FASTQ quality string (ASCII-33 encoded)
        
    Returns:
        List of Phred quality scores
    """
    return [ord(c) - 33 for c in qual_string]


def mean_quality(qual_string: str) -> float:
    """Calculate mean Phred quality score
    
    Args:
        qual_string: FASTQ quality string
        
    Returns:
        Mean quality score
    """
    scores = quality_scores(qual_string)
    return sum(scores) / len(scores) if scores else 0.0
