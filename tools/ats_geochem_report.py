#!/usr/bin/env python3
"""HTML report of ATS(-EcoSIM) runs with reactive-transport chemistry; see tools/README.md or `ats_geochem_report.py --help`."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from geochem_report.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
