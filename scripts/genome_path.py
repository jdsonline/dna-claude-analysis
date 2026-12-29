"""Locate the raw genome export, so no personal filename is stored in the repo."""

import glob
import os
import sys


def find_genome_file(base_path):
    """Return the single data/genome_*.txt file, or exit with a clear message."""
    pattern = os.path.join(base_path, "data", "genome_*.txt")
    matches = sorted(glob.glob(pattern))
    if not matches:
        sys.exit(f"No genome file found. Expected one matching: {pattern}")
    if len(matches) > 1:
        sys.exit("More than one genome file found, keep only one:\n  " + "\n  ".join(matches))
    return matches[0]
