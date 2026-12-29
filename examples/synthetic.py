"""Compatibility entry point for running the example from a checkout."""
from pathlib import Path
import sys

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dbg_cleaner.synthetic import PATHS, RELOCATIONS, generate, main

if __name__ == "__main__":
    main()
