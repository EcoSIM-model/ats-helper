"""Command line of the microbial report: `ats_microbe_report.py RUN [options]`."""
import argparse
import sys

from geochem_report.data import Run, RunError

from .hill_report import build_hill_report
from .report import build_report


def is_hillslope(run):
    """True for a run on a row of several columns (a hillslope): the report then resolves position along the slope."""
    try:
        return Run(run).geometry().ncol > 1
    except RunError:
        return False


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="ats_microbe_report.py",
        description="HTML report of one ATS-EcoSIM run with the microbial model (ATS-EcoSIM only, no standalone EcoSIM): biomass of the "
                    "heterotrophic and autotrophic functional groups (C, N, P), production and consumption of CO2, O2, CH4 and the other "
                    "transported species, and the transport of the dissolved species. Reads the outputs only; runs nothing.",
        epilog="Example:\n  ats_microbe_report.py cases/microbe_bgc_column/pairs/uniform_mesh.microbe_bgc_pheno_deciduous_year/ats\n"
               "  # writes docs/reports/uniform_mesh.microbe_bgc_pheno_deciduous_year_ats/report.html",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="the run folder (it holds ats_vis_data.h5, or a folder below it does)")
    ap.add_argument("--name", help="report name: the folder docs/reports/NAME is used (default: the test's name + _ats)")
    ap.add_argument("--out", help="output folder instead of docs/reports/NAME; writes report.html and metrics.json")
    ap.add_argument("--title")
    ap.add_argument("--zmax", type=float, help="deepest depth [m] of the depth-time maps (default: the whole column, 3 m for one deeper than 6 m)")
    ap.add_argument("--tmax", type=float, help="hillslope runs: read and report only the first TMAX days (snapshots, hourly records, every figure and number)")
    a = ap.parse_args(argv)
    try:
        if is_hillslope(a.run):
            path = build_hill_report(a.run, out=a.out, title=a.title, name=a.name, zmax=a.zmax, tmax=a.tmax)
        else:
            if a.tmax is not None:
                print("warning: --tmax applies to hillslope runs only; ignored", file=sys.stderr)
            path = build_report(a.run, out=a.out, title=a.title, name=a.name, zmax=a.zmax)
    except RunError as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
    print(path)
    return 0
