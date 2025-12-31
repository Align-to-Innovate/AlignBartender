"""
Logging setup for NISTBartender

Replaces IDisplaysOutputText interface from C# version
"""

import logging
from logging.handlers import RotatingFileHandler
from pathlib import Path
from typing import Optional


def setup_logger(
    output_dir: str, 
    stage: str, 
    console_level: int = logging.INFO,
    file_level: int = logging.DEBUG
) -> logging.Logger:
    """Setup logger with console and file handlers
    
    Args:
        output_dir: Directory for log file
        stage: Processing stage name (parsing, clustering, sorting)
        console_level: Logging level for console output
        file_level: Logging level for file output
        
    Returns:
        Configured logger instance
    """
    logger_name = f'nist_bartender.{stage}'
    logger = logging.getLogger(logger_name)
    logger.setLevel(logging.DEBUG)
    
    # Remove existing handlers to avoid duplicates
    logger.handlers.clear()
    
    # Console handler
    console = logging.StreamHandler()
    console.setLevel(console_level)
    console_fmt = logging.Formatter('%(message)s')
    console.setFormatter(console_fmt)
    logger.addHandler(console)
    
    # File handler with rotation to prevent disk fill
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    log_file = output_path / f'{stage}.log'
    
    # Use RotatingFileHandler: max 100MB per file, keep 2 backup files
    # This prevents filling the disk on very large datasets
    file_handler = RotatingFileHandler(
        log_file, 
        mode='w', 
        maxBytes=100*1024*1024,  # 100 MB
        backupCount=2,
        encoding='utf-8'
    )
    file_handler.setLevel(file_level)
    file_fmt = logging.Formatter(
        '%(asctime)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )
    file_handler.setFormatter(file_fmt)
    logger.addHandler(file_handler)
    
    # Prevent propagation to root logger
    logger.propagate = False
    
    return logger


def get_logger(name: Optional[str] = None) -> logging.Logger:
    """Get logger instance
    
    Args:
        name: Logger name (uses 'nist_bartender' if None)
        
    Returns:
        Logger instance
    """
    if name is None:
        name = 'nist_bartender'
    return logging.getLogger(name)
