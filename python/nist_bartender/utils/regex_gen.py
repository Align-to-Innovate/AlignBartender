"""
Auto-regex generation for lineage tag extraction

Ported from MainWindow.xaml.cs autoRegexButton_Click logic
"""

import re
from typing import Tuple


def generate_lintag_regex(
    lintag_pattern: str,
    left_flank: str,
    right_flank: str,
    ins_rate: float,
    del_rate: float,
    flank_errors: int = 0,
    ignore_single_const: bool = False
) -> Tuple[str, Tuple[int, int, int]]:
    """Auto-generate regex for lineage tag extraction
    
    Args:
        lintag_pattern: Lin-tag pattern with * for random bases
        left_flank: Flanking sequence before lin-tag
        right_flank: Flanking sequence after lin-tag
        ins_rate: Expected insertion rate (%)
        del_rate: Expected deletion rate (%)
        flank_errors: Allowed errors in flanking sequences (0 or 1)
        ignore_single_const: Ignore single constant bases between *'s
        
    Returns:
        Tuple of (regex_string, (min_length, nominal_length, max_length))
    """
    from .sequence import regex_with_one_snip
    
    # Process left flank
    if flank_errors == 0:
        left_regex = left_flank
    else:
        left_regex = regex_with_one_snip(left_flank)
    
    # Process lineage tag pattern
    lintag = lintag_pattern
    lintag_len = len(lintag)
    
    # Optionally ignore single constants between *'s
    if ignore_single_const:
        lintag = re.sub(r'(?<=\*).(?=\*)', '*', lintag)
    
    # Calculate min/nominal/max lengths from * runs
    midlen = 0
    matches = re.findall(r'\*+', lintag)
    for match in matches:
        midlen += len(match)
    
    d_min = midlen * (1 - del_rate / 100.0)
    min_len = int(round(d_min)) + (lintag_len - midlen)
    
    d_max = midlen * (1 + ins_rate / 100.0)
    max_len = int(round(d_max)) + (lintag_len - midlen)
    
    nominal_len = lintag_len
    
    # Generate long and short regex versions
    # Long: try longer lengths first, Short: try shorter lengths
    lintag_long = _condense_repeated_ns_long(lintag)
    lintag_short = _condense_repeated_ns_short(lintag)
    
    # Replace remaining * with .
    lintag_long = lintag_long.replace('*', '.')
    lintag_short = lintag_short.replace('*', '.')
    
    regex_str_long = left_regex + lintag_long
    regex_str_short = left_regex + lintag_short
    
    # Process right flank
    if flank_errors == 0:
        regex_str_long += right_flank
        regex_str_short += right_flank
    else:
        right_one_snip = regex_with_one_snip(right_flank)
        regex_str_long += right_one_snip
        regex_str_short += right_one_snip
    
    # Combine into alternation: try long first, then short
    final_regex = f"({regex_str_long})|({regex_str_short})"
    
    return final_regex, (min_len, nominal_len, max_len)


def _condense_repeated_ns_long(pattern: str) -> str:
    """Replace runs of *'s with regex quantifiers (long version)
    
    For longer-than-nominal matches.
    """
    def replace_func(match):
        run_len = len(match.group(0))
        return f".{{{run_len},{run_len+5}}}"  # Allow up to +5 extra
    
    return re.sub(r'\*+', replace_func, pattern)


def _condense_repeated_ns_short(pattern: str) -> str:
    """Replace runs of *'s with regex quantifiers (short version)
    
    For shorter-than-nominal matches.
    """
    def replace_func(match):
        run_len = len(match.group(0))
        min_len = max(1, run_len - 5)  # Allow down to -5
        return f".{{{min_len},{run_len}}}"
    
    return re.sub(r'\*+', replace_func, pattern)
