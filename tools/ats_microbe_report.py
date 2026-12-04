#!/usr/bin/env python3
"""HTML report of an ATS-EcoSIM run with the microbial model (ATS-EcoSIM only); see tools/README.md or `ats_microbe_report.py --help`."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from microbe_report.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
