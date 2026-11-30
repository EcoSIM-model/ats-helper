"""Command line of the ATS-EcoSIM pairs tooling.

    python tools/ats_pairs.py pair      CASE [--only T ...] [--start-temperature K|xml] [--population X=V ...] [...]
    python tools/ats_pairs.py run       CASE [standalone|ats|both] [--jobs N] [--only T ...] [--container NAME]
    python tools/ats_pairs.py summarize CASE [standalone|ats|both] [--only T ...] [--container NAME]
    python tools/ats_pairs.py report    CASE [--only T ...] [--check] [--out DIR]
    python tools/ats_pairs.py all       CASE [--container NAME] [--jobs N] [pair options]

CASE is a folder with ATS-EcoSIM inputs (*.xml) or EcoSIM namelists (*.namelist, multi-column landscapes) and
their data, for example cases/pft_tests or cases/ert_hillslope. For every
input `pair` writes a matched standalone EcoSIM case and a revised ATS input under CASE/pairs/<test>/,
`run` runs both with a watchdog, `report` compares them, and `all` does the three in turn. `run` and
`summarize` need only the standard library. With --container NAME any command runs inside that Docker
container, where the executables, the Python packages and the ATS meshing tools' exodus wrapper are, so
the whole workflow needs only Docker; without it, on the host (numpy, h5py, netCDF4, matplotlib and an
exodus wrapper). The reports are written to docs/reports/<case folder name>/ of the ats-helper checkout
(--out DIR chooses another folder).
"""

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path

from . import case as case_mod
from . import jobs as jobs_mod
from . import render, runner


def _add_common(p, only=True):
    p.add_argument("case", help="case folder with the ATS-EcoSIM inputs (*.xml) or EcoSIM namelists (*.namelist)")
    p.add_argument("--container", help="run the command inside this Docker container (the workspace is /ats-helper there)")
    if only:
        p.add_argument("--only", nargs="*", help="only these tests (input file names without .xml or .namelist)")


def _add_pair(p):
    d = case_mod.OPTIONS
    p.add_argument("--ecosim-src", help="EcoSIM source tree: PFT file and templates (default: repos/dev/ecosim or repos/ecosim)")
    p.add_argument("--ats-src", help="ATS source tree, for tools/meshing/meshing_ats (default: repos/dev/ats or the Amanzi one)")
    p.add_argument("--start-temperature", default=str(d["start_temperature"]), metavar="K|xml",
                   help=f"start temperature [K] of both models (default {d['start_temperature']}); the ATS bottom "
                        "temperature becomes this + 0.28 K. 'xml' keeps the input's own")
    p.add_argument("--days", type=int, default=d["days"],
                   help=f"run length [d] of a namelist test, at most 365 per standalone year (default {d['days']}); "
                        "an ATS input has its own")
    p.add_argument("--layers", type=int, default=d["layers"], help=f"graded layers of the column (default {d['layers']})")
    p.add_argument("--top-dz", type=float, default=d["top_dz"], help=f"top layer thickness [m] (default {d['top_dz']})")
    p.add_argument("--particle-density", type=float, default=d["particle_density"], help="standalone particle density [Mg m-3]")
    p.add_argument("--soil-albedo", type=float, default=d["soil_albedo"], help="standalone soil albedo")
    p.add_argument("--wind-height", type=float, default=None, help="wind reference height [m] (default: the input's)")
    p.add_argument("--longwave", choices=["ats"], default=None, help="give the standalone the sky longwave ATS computes")
    p.add_argument("--co2-ppm", default=str(d["co2_ppm"]), metavar="PPM|none",
                   help=f"atmospheric CO2 [ppm] of both models (default {d['co2_ppm']:g}): the ATS PK's `atmospheric CO2` and "
                        "the standalone's `atm_co2_fix`. 'none' leaves both alone (ATS 415 ppm, the standalone the GHG file's "
                        "January value of each year). Microbe pairs take it from the input")
    p.add_argument("--population", nargs="*", default=[], metavar="TEST|PFT|GROUP=VALUE",
                   help="living population [plants m-2], for example shrub=2 or pft_shrub_lai1=2")
    p.add_argument("--pft-file", help="PFT parameter file for the microbe pairs, when the input's own is not in the EcoSIM tree")
    p.add_argument("--build", choices=["auto", "fork", "merged"], default="auto",
                   help="microbe pairs: the features of the executables (default auto: read from --ecosim-src and --ats-src, "
                        "which must be the trees they were built from)")
    p.add_argument("--start-day", default="auto", metavar="auto|input|N",
                   help="microbe pairs: day of year [0-364] both models start on (auto: 0 on a merged build, the input's on a fork build)")
    p.add_argument("--dry-run", action="store_true", help="print the plan and write nothing")


def _add_run(p):
    p.add_argument("--jobs", type=int, default=1, help="tests run at the same time (default: 1)")
    p.add_argument("--np", type=int, default=1, help="MPI ranks per ATS run (default: 1)")
    p.add_argument("--ats", default="ats", help="ATS executable (default: ats on PATH)")
    p.add_argument("--exe", default=jobs_mod.DEFAULT_STANDALONE_EXE, help="standalone EcoSIM executable")
    p.add_argument("--min-dt-days", type=float, default=1e-5, help="stop an ATS run below this timestep [days]")
    p.add_argument("--max-wall-min", type=float, default=None,
                   help="wall-clock limit per test [min] (default: 60 for standalone, 45 for ats)")
    p.add_argument("--max-log-gb", type=float, default=15, help="log size limit per test [GB]")


def build_parser():
    ap = argparse.ArgumentParser(prog="ats_pairs.py", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)

    p = sub.add_parser("pair", help="write the matched standalone cases and revised ATS inputs")
    _add_common(p)
    _add_pair(p)

    p = sub.add_parser("run", help="run the tests with a watchdog")
    _add_common(p)
    p.add_argument("backend", nargs="?", choices=[*jobs_mod.BACKENDS, "both"], default="both")
    _add_run(p)
    p.add_argument("--dry-run", action="store_true", help="list the runs, start nothing")

    p = sub.add_parser("summarize", help="re-evaluate finished runs from their logs")
    _add_common(p)
    p.add_argument("backend", nargs="?", choices=[*jobs_mod.BACKENDS, "both"], default="both")

    p = sub.add_parser("report", help="write the comparison report")
    _add_common(p)
    p.add_argument("--out", help="output directory (default: docs/reports/<case folder name>)")
    p.add_argument("--check", action="store_true", help="exit with status 1 if any graded quantity is red")

    p = sub.add_parser("all", help="pair, run both models and report")
    _add_common(p)
    _add_pair(p)
    _add_run(p)
    p.add_argument("--out", help="report directory (default: docs/reports/<case folder name>)")
    p.add_argument("--check", action="store_true", help="exit with status 1 if any graded quantity is red")
    return ap


def in_container(name, argv, case):
    """re-run this command inside a container, where the workspace is /ats-helper"""
    rel = os.path.relpath(Path(case).resolve(), render.WORKSPACE)
    if rel.startswith(".."):
        print(f"error: {case} is outside the workspace, which is what the container mounts", file=sys.stderr)
        return 2
    forwarded, skip = [], False
    for i, a in enumerate(argv):
        if skip:
            skip = False
        elif a == "--container":
            skip = True
        elif a.startswith("--container="):
            pass
        else:
            forwarded.append(rel if i == 1 else a)          # argv[0] is the command, argv[1] the case
    cmd = "cd /ats-helper && python3 -B tools/ats_pairs.py " + " ".join(shlex.quote(a) for a in forwarded)
    return subprocess.call(["docker", "exec", "-i", name, "bash", "--login", "-c", cmd])


def _options(args):
    start = args.start_temperature
    return {"start_temperature": "xml" if start == "xml" else float(start), "layers": args.layers, "days": args.days,
            "top_dz": args.top_dz, "particle_density": args.particle_density, "soil_albedo": args.soil_albedo,
            "wind_height": args.wind_height, "longwave": args.longwave,
            "co2_ppm": None if str(args.co2_ppm).lower() == "none" else float(args.co2_ppm)}


def _is_microbe_case(case):
    """True if the inputs of the case have the microbial model on (the microbe pairs, see microbe.py)"""
    from . import microbe, xmledit
    flags = [microbe.is_microbe_input(xmledit.parse_xml(p.read_text()).getroot()) for p in sorted(case.root.glob("*.xml"))]
    if any(flags) and not all(flags):
        raise case_mod.CaseError("the case mixes inputs with and without the microbial model; keep them in separate folders")
    return bool(flags) and all(flags)                         # a namelist-only case (a hillslope) has no input to ask


def do_pair(case, args, only):
    from . import pairs                                       # needs numpy, h5py, netCDF4
    if _is_microbe_case(case):
        from . import microbe
        try:
            opts = {"build": args.build, "start_day": args.start_day}
            if args.pft_file:
                opts["pft_file_path"] = args.pft_file
            if args.layers != case_mod.OPTIONS["layers"]:       # the vegetation pairs' defaults do not apply here
                opts["layers"] = args.layers
            if args.top_dz != case_mod.OPTIONS["top_dz"]:
                opts["top_dz"] = args.top_dz
            microbe.generate_pairs(case, opts, args.ecosim_src, only, args.dry_run, args.ats_src)
        except (case_mod.CaseError, FileNotFoundError) as err:
            print(f"error: {err}", file=sys.stderr)
            return 2
        return 0
    populations = {}
    for item in args.population:
        key, _, value = item.partition("=")
        try:
            populations[key] = float(value)
        except ValueError:
            print(f"error: --population wants NAME=VALUE, got {item!r}", file=sys.stderr)
            return 2
    try:
        pairs.generate_pairs(case, _options(args), args.ecosim_src, args.ats_src, only, populations, args.dry_run)
    except (case_mod.CaseError, FileNotFoundError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
    return 0


def do_run(case, args, only, backends, summarize=False):
    status = 0
    for backend in backends:
        if summarize:
            job_list = jobs_mod.build_jobs(case, backend, only, require_inputs=False)
            results = runner.summarize_jobs(job_list)
        else:
            job_list = jobs_mod.build_jobs(case, backend, only, args.ats, args.np, args.exe)
            wall = args.max_wall_min if args.max_wall_min is not None else (60 if backend == "standalone" else 45)
            print(f"Case: {case.root}; {backend}; {len(job_list)} tests; jobs={args.jobs}")
            results = runner.run_jobs(job_list, args.jobs, getattr(args, "dry_run", False), min_dt_days=args.min_dt_days,
                                      max_wall_s=wall * 60, max_log_gb=args.max_log_gb)
        # the summary file covers the whole case, so a subset (--only) must not overwrite it
        runner.print_summary(results, None if only else jobs_mod.summary_file(case, backend))
        if any(s not in ("PASSED", "skipped") for _, s, _ in results):
            status = 1
    return status


def do_report(case, args, only):
    out = Path(args.out) if args.out else render.default_report_dir(case)
    if _is_microbe_case(case):
        from . import report_microbe                          # needs numpy, h5py, netCDF4, matplotlib
        return report_microbe.build_report(case, only, out)
    from . import report, report_bare, report_hill            # needs numpy, h5py, netCDF4, matplotlib
    status = 0
    tests = case.tests(only, kind="xml")
    names = {t.name for t in tests}
    bare = [t.name for t in tests if t.is_baseline]
    vegetated = case.tests(only, baseline=False, kind="xml")
    landscapes = [t.name for t in case.tests(only, kind="namelist")]
    if vegetated and (only or any(t.group is not None for t in vegetated)):   # `only` stays as asked: unpaired tests are an error then
        status = report.build_report(case, "matched", only, out, args.check)
    for name in bare:
        if report_bare.build(case, name, out) and only and name in names:
            status = status or 1                              # an explicit request that could not be met
    for name in landscapes:                                   # multi-column tests: one report each
        status = report_hill.build(case, name, out, args.check) or status
    if not names and not landscapes:
        print("nothing to report")
        return 1
    return status


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(argv)
    if args.container:                       # the whole command runs there (it has no --container inside)
        return in_container(args.container, argv, args.case)
    try:
        case = case_mod.load(args.case)
    except case_mod.CaseError as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
    only = set(args.only) if getattr(args, "only", None) else None
    backends = lambda: jobs_mod.BACKENDS if args.backend == "both" else (args.backend,)

    try:
        if args.command == "pair":
            return do_pair(case, args, only)
        if args.command == "run":
            return do_run(case, args, only, backends())
        if args.command == "summarize":
            return do_run(case, args, only, backends(), summarize=True)
        if args.command == "report":
            return do_report(case, args, only)
        # all: pair, run both models, then report; a failed run does not stop the report of the others
        status = do_pair(case, args, only)
        if status or args.dry_run:
            return status
        run_status = do_run(case, args, only, jobs_mod.BACKENDS)
        if run_status:
            print("some runs did not complete; building the report from the runs that did", file=sys.stderr)
        return do_report(case, args, only) or run_status
    except (case_mod.CaseError, FileNotFoundError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 2
