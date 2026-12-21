"""Command-line entry point for the shared synonym audit."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pynnotate.main.audit import *

if __name__ == "__main__":
    raise SystemExit(main())
