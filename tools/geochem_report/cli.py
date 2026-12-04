"""Command line of the geochemistry report: `ats_geochem_report.py RUN [options]`."""
import argparse
import sys

from .data import RunError
from .report import build_report


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="ats_geochem_report.py",
        description="HTML report of an ATS(-EcoSIM) run with reactive-transport chemistry: pH, aqueous chemistry, minerals, microbes "
                    "and run checks; optionally compared with a run without chemistry and with further runs. Reads the outputs only.",
        epilog="Examples:\n  ats_geochem_report.py RUN_DIR                      # writes docs/reports/<run folder name>/report.html\n"
               "  ats_geochem_report.py RUN_DIR --nochem TWIN_DIR --days 140 --name my_site\n"
               "  ats_geochem_report.py RUN_DIR --nochem TWIN_DIR --compare 'EcoSIM pH 7=CONTROL_DIR'",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="the run folder with chemistry (it holds ats_vis_data.h5, or a folder below it does)")
    ap.add_argument("--label", help="its name in the report (default: its folder name)")
    ap.add_argument("--nochem", metavar="RUN", help="the same input without chemistry, to compare with")
    ap.add_argument("--nochem-label", default="without chemistry", help="its name in the report")
    ap.add_argument("--compare", action="append", default=[], metavar="LABEL=RUN",
                    help="a further run to compare (a control, another parameter set); at most two comparison runs in all")
    ap.add_argument("--days", type=float, help="use only the first N days (default: the days every run reached)")
    ap.add_argument("--species", help="comma-separated species for the figures and tables (ALK = total HCO3- minus total H+)")
    ap.add_argument("--notes", metavar="FILE", help="a text (paragraphs separated by blank lines) or .html file inserted as a Notes section")
    ap.add_argument("--title")
    ap.add_argument("--ymax", type=float, help="deepest depth (m) of the maps")
    ap.add_argument("--name", help="report name: the folder docs/reports/NAME is used (default: the run folder's name)")
    ap.add_argument("--out", help="output folder instead of docs/reports/NAME; writes report.html and metrics.json")
    a = ap.parse_args(argv)
    comps = []
    if a.nochem:
        comps.append((a.nochem_label, a.nochem))
    for c in a.compare:
        if "=" not in c:
            ap.error(f"--compare needs LABEL=RUN, got {c!r}")
        lab, d = c.split("=", 1)
        comps.append((lab, d))
    if len(comps) > 2:
        ap.error("at most two comparison runs (three series fit the palette)")
    try:
        path = build_report(a.run, comps, out=a.out, title=a.title, days=a.days,
                            species=[s.strip() for s in a.species.split(",")] if a.species else None,
                            notes=a.notes, ymax=a.ymax, labels={"primary": a.label} if a.label else None, name=a.name)
    except RunError as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
    print(path)
    return 0
