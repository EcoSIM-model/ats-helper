# ATS helper

Download, build and run ATS with the EcoSIM process kernel in an Ubuntu 24.04 Docker container, reproduce
the bundled cases, and compare ATS-EcoSIM with standalone EcoSIM. The launcher is adapted from
[EcoSIM's Docker launcher](https://github.com/EcoSIM-model/EcoSIM/blob/main/run_docker.sh).

Requires Git and a running Docker (Docker Desktop on macOS, Docker Engine on Linux).

## Task skills

Ask the agent in plain words; each request below runs the matching skill (in
[`.agents/skills/`](.agents/skills), also exposed as `.claude/skills`).

| Skill | Example request |
| --- | --- |
| [Download ATS and EcoSIM](.agents/skills/download-ats/SKILL.md) | "download ats-ecosim" |
| [Build ATS with EcoSIM](.agents/skills/build-ats-ecosim/SKILL.md) | "build ats-ecosim with 4 jobs" |
| [Reproduce a bundled case](.agents/skills/reproduce-case/SKILL.md) | "reproduce 200day-adaptive" or "reproduce pft_tests" |
| [Configure a coupled case](.agents/skills/configure-ats-ecosim-case/SKILL.md) | "Set up prescribed phenology and map PFTs onto my surface mesh" |
| [Prepare hourly forcing](.agents/skills/prepare-ats-ecosim-forcing/SKILL.md) | "Convert my DayMet data to hourly ATS–EcoSIM forcing and validate it" |
| [Extend the interface](.agents/skills/extend-ats-ecosim-interface/SKILL.md) | "Pass a new variable between ATS and EcoSIM with matching C/Fortran layouts" |
| [Diagnose coupling behavior](.agents/skills/diagnose-ats-ecosim-coupling/SKILL.md) | "Investigate surface-temperature oscillations, snowmelt, or a failed timestep" |
| [Add Alquimia geochemistry](.agents/skills/add-alquimia-geochemistry/SKILL.md) | "Add PFLOTRAN geochemistry through Alquimia to my microbe-model input and check it" |
| [Design the geochemistry–microbe network](.agents/skills/design-geochemistry-microbe-network/SKILL.md) | "Which of these reactions should the engine compute and which EcoSIM, and what do they exchange?" |
| Paired-model [tools](#tools) (no skill) | "Run the pft_tests pairs and build the comparison report" |

Skills link to focused references and name the source revisions they were checked against; recheck them
before applying examples to another version.

## Start the environment

```bash
./run_docker.sh --ubuntu                 # add --platform linux/amd64 for an x86 build on Apple Silicon
```

This builds the compiler image and opens a shell. The repository is mounted at `/ats-helper`; a Docker
volume per architecture is mounted at `/ats-build` (dependencies, build files, installed ATS). Both persist
after you exit. Use the native architecture (emulated builds are much slower); ARM64 and AMD64 use separate
volumes. `--fresh` rebuilds the compiler image only.

The launcher saves the container's full ID, image and mounts in `.docker/container.json` (one record per
session under `.docker/containers/`, ignored by Git). The skills read it and run in that container with
`docker exec`.

## Download the sources

The default sources are the set `ats-ecosim-microbes` of [`sources.json`](sources.json): Amanzi
(`jinyun1tang/amanzi`), ATS from `AndrewGraus/ats` and EcoSIM from `EcoSIM-model/EcoSIM`, both on the branch
`agraus/ecosim_microbes` (the microbial model and the sources of the microbe twins). The set pins the commit at
the tip of each branch, so a download is repeatable; when you push more to a branch, move its pin in
`sources.json`. The older set `ats-ecosim` (ATS `ecosim-pk-only`, EcoSIM `standalone_match`) is the one
`cases/pft_tests` uses (`--case pft_tests`). Put the default sources in `repos/` with:

```bash
python3 docker/fetch_sources.py        # or: ./run_docker.sh --fetch-sources
```

This clones `repos/amanzi` (ATS is its `src/physics/ats`) and `repos/ecosim`. It needs only git, Python and
network access. Existing checkouts are never changed: if `repos/amanzi` and `repos/ecosim` are already there,
the script only reports whether they are at the pinned commits. `--set NAME` or `--case NAME` selects another
set. To build other revisions, clone them into those two folders yourself (inside the container the login
shell sets `AMANZI_SRC_DIR`, `ATS_SRC_DIR` and `ECOSIM_SRC_DIR`); for repeatable results pin commits, not
branches. `./reproduce.sh pft_tests` fetches the same sources into its own volume, then builds, runs and
checks the pairs.

## Build ATS with EcoSIM

Commit any edits in the EcoSIM checkout, then build on the host:

```bash
./run_docker.sh --ubuntu --build-ats-ecosim            # JOBS=4 ./run_docker.sh ... for four compile jobs
```

If `repos/amanzi` and `repos/ecosim` do not exist yet, the build fetches the pinned set first (see above).
Your own checkouts are built as they are; `ATS_HELPER_SOURCES=local` skips the fetch step altogether. The
ATS checkout must contain the EcoSIM kernel (`src/pks/ecosim/EcoSIM_ATS_interface.cc`).

The build compiles the third-party libraries, ATS and EcoSIM (from the committed `repos/ecosim`) into the
volume; the first one takes about 20 minutes with 8 jobs (longer with fewer). A cached EcoSIM of another commit stops the build: use a separate volume.
Do not run `git submodule update` in Amanzi afterwards, it restores Amanzi's recorded ATS commit.

Results, inside the container: `ats` is `/ats-build/install/amanzi/bin/ats` (check
`ats --list_pks | grep EcoSIM`); logs and source revisions are in `/ats-build/logs/`.

### Geochemistry (Alquimia) is in the default build

The default build includes PETSc, PFLOTRAN, CrunchTope and Alquimia, in the volume `ats-helper-build-geochem-<arch>`, and
requires `chemistry alquimia` in `ats --list_pks` at the end. From the same sources it gives bit-identical results to a
build without them (checked for the microbe box, the column and the 8-rank hillslope), at about 0.7 GB more volume and
about the same build time.

```bash
JOBS=8 ./run_docker.sh --build-ats-ecosim                    # with geochemistry (default)
JOBS=8 ./run_docker.sh --build-ats-ecosim --no-geochemistry  # PETSc, PFLOTRAN, CrunchTope, Alquimia left out; volume ats-helper-build-<arch>
```

A build tree cannot be switched between the two, hence the two volumes (`ats-helper-build-<arch>` is also what older
builds of this repository used). `--geochemistry` is still accepted. Reactive transport needs the one-line EcoSIM PK change
in [the feasibility note](docs/alquimia-ecosim-feasibility.md). `--reproduce` always builds without geochemistry in its own volume
(`--reproduce` with `--geochemistry` is refused).

## Build ATS without EcoSIM

Inside the container, with ATS checked out:

```bash
cd "$ATS_BASE"
bash "$AMANZI_SRC_DIR/bootstrap.sh" --opt --parallel=2 \
    --with-mpi="$OPENMPI_DIR" --with-cmake=/usr/bin/cmake --with-ctest=/usr/bin/ctest \
    --with-python=/usr/bin/python3 --enable-shared --enable-clm \
    --disable-structured --enable-unstructured --enable-mesh_mstk --disable-mesh_moab \
    --enable-hypre --enable-silo --disable-petsc \
    --disable-amanzi_physics --enable-ats_physics --disable-geochemistry \
    --disable-build_user_guide --ats_dev \
    --amanzi-install-prefix="$AMANZI_DIR" --amanzi-build-dir="$AMANZI_BUILD_DIR" \
    --tpl-install-prefix="$AMANZI_TPLS_DIR" --tpl-build-dir="$AMANZI_TPLS_BUILD_DIR" \
    --tpl-download-dir="$ATS_BASE/downloads" --tools-download-dir="$ATS_BASE/downloads" \
    --tools-build-dir="$ATS_BASE/build/tools" --tools-install-prefix="$ATS_BASE/install/tools"
```

These are the options of [`docker/build-ats-ecosim.sh`](docker/build-ats-ecosim.sh) without
`--enable-ecosim`. To rebuild only ATS with unchanged dependencies, replace the three `--tpl-*` arguments
by `--tpl-config-file="$AMANZI_TPLS_DIR/share/cmake/amanzi-tpl-config.cmake"`. Changing compilers or build
options needs a clean build tree.

## Run ATS

Put the input and its data in the mounted repository and run from that directory:

```bash
cd /ats-helper/path/to/case
ats --xml_file=input.xml
mpiexec --allow-run-as-root -n 2 ats --xml_file=input.xml     # MPI, in the default root shell
```

Outputs under `/ats-helper` appear on the host (owned by root on Linux).

## Reproduce a bundled case

```bash
./reproduce.sh 200day-adaptive      # one 200-day column, compared with a reference checkpoint
./reproduce.sh pft_tests            # the 14 ATS-EcoSIM / standalone EcoSIM pairs of the pft_tests inputs
```

Each case pins the Amanzi, ATS and EcoSIM commits (inline in its `case.json`, or by naming a set of
[`sources.json`](sources.json)) and the checksums of its inputs, downloads the sources,
builds in its own volume (separate from your development build; the first build takes 20-30 minutes with 8 jobs), runs, and
writes an HTML report under `build-logs/reproduce/<case>/<run>/`. A nonzero exit means preparation, build,
simulation or comparison failed; read the report and logs. Options: `JOBS=4` (compile jobs),
`--prepare-only` (download and verify sources and inputs only), `--platform linux/arm64|linux/amd64`.

The reference results are Ubuntu ARM64, single-rank; other platforms may fail the strict comparison. Ubuntu
packages and transitive downloads are not locked (the report records the image ID and package versions).
Details: [`cases/200day-adaptive/REPRODUCE.md`](cases/200day-adaptive/REPRODUCE.md) and
[`cases/pft_tests/REPRODUCE.md`](cases/pft_tests/REPRODUCE.md).

To add a case, create `cases/<name>/case.json` with its sources (a set name from `sources.json`, or full commit
hashes inline) and SHA-256 checksums (see the existing two), commit the whole folder, and use a new name for a changed baseline. Readers need the helper
revision that contains the case; the pins do not follow later branch updates.

## Geochemistry (Alquimia) cases

[`cases/mancos_weathering_column`](cases/mancos_weathering_column/README.md) and
[`cases/mancos_weathering_hillslope`](cases/mancos_weathering_hillslope/README.md) couple Alquimia (PFLOTRAN) to the
EcoSIM microbe model and prescribed phenology for Mancos Shale weathering. They need a geochemistry build
(the default `./run_docker.sh --build-ats-ecosim`) and have run 30 days (column) and 2 days (hillslope) there; the
chemistry is a placeholder, not a calibrated model. Each case has a `*_no_chemistry.xml` twin that runs the EcoSIM side
on a build without Alquimia. [`cases/microbe_bgc_hillslope`](cases/microbe_bgc_hillslope/README.md) is the same hillslope with the EcoSIM
biogeochemistry only (17 species, no geochemistry at all); `tools/ats_microbe_report.py` reports it. What the coupling does not represent and what to decide:
[`docs/alquimia-ecosim-feasibility.md`](docs/alquimia-ecosim-feasibility.md).

## Tools

| Tool | What it does |
| --- | --- |
| [`run_docker.sh`](run_docker.sh) | builds the compiler image, then opens a shell (`--ubuntu`), builds ATS-EcoSIM (`--build-ats-ecosim`) or runs a case (`--reproduce CASE`) |
| [`reproduce.sh`](reproduce.sh) `CASE` | shorthand for `run_docker.sh --reproduce CASE`; lists the available cases |
| [`docker/build-ats-ecosim.sh`](docker/build-ats-ecosim.sh) | the in-container build that `--build-ats-ecosim` and the reproduction run |
| [`docker/reproduce_case.py`](docker/reproduce_case.py) | fetches the pinned sources, builds, runs and verifies a case (`200day-adaptive`, `pft_tests`) |
| [`docker/fetch_sources.py`](docker/fetch_sources.py) | puts the pinned sources of [`sources.json`](sources.json) in `repos/` (or `--dest`); never changes existing checkouts |
| [`docker/lock_pairs_case.py`](docker/lock_pairs_case.py) | writes `<case folder>/case.json` from a finished run of a case folder; refuses unless every run passed |
| [`tools/ats_pairs.py`](tools/ats_pairs.py) | the paired-model tool below |
| [`tools/ats_alquimia_check.py`](tools/ats_alquimia_check.py) `INPUT.xml` | static checks of an ATS-EcoSIM input with Alquimia: species list against the engine and EcoSIM's tracer slots, database closure, conditions, mineral and exchange fields, microbes counted twice (`--ats-src` also checks the EcoSIM PK source) |
| [`tools/ats_geochem_report.py`](tools/ats_geochem_report.py) `RUN` | HTML report of a run with reactive-transport chemistry, from its outputs only: pH, aqueous chemistry, minerals, EcoSIM microbes and run checks; `--nochem RUN` and `--compare LABEL=RUN` add comparisons with a run without chemistry or a control; any site, column or slope (see [tools/README.md](tools/README.md#geochemistry-report)) |
| [`tools/ats_microbe_report.py`](tools/ats_microbe_report.py) `RUN` | HTML report of one ATS-EcoSIM run with the microbial model (ATS only, no standalone): C, N and P of the heterotrophic and autotrophic functional groups against time, production and consumption of CO2, O2 and CH4 and of every other transported species, and the transport of the dissolved species; for a hillslope (a row of columns) also respiration and denitrification in space and the budget by slope segment; from the outputs only (see [tools/README.md](tools/README.md#microbe-report-ats-ecosim-only)) |

`tools/ats_pairs.py` turns a case folder into matched pairs and compares them. A case folder, for example
[`cases/pft_tests`](cases/pft_tests) (bare ground plus PFT columns over LAI), holds ATS-EcoSIM inputs
(`<test>.xml`, any number) and the data they refer to, and no scripts. For each input it writes a standalone
EcoSIM case and a revised ATS input on the same graded column, derived from the input itself. A folder may
hold EcoSIM namelists (`<test>.namelist`) of multi-column landscapes instead, such as
[`cases/ert_hillslope`](cases/ert_hillslope) (six columns on a slope, trees upslope and grass downslope); the
ATS-EcoSIM input, mesh and forcing are then generated from the namelist and the report compares every column.

| Command | What it does | Where |
| --- | --- | --- |
| `pair CASE` | writes `CASE/pairs/<test>/`: the standalone EcoSIM case and the revised ATS input of each `<test>.xml`, plus a README of what is and is not matched | container or host |
| `run CASE [standalone\|ats\|both]` | runs the pairs with a watchdog and writes `status.txt` per run and a summary file | container |
| `summarize CASE` | re-evaluates finished runs from their logs, runs nothing | either |
| `report CASE` | comparison report `docs/reports/<case folder name>/index.html` (`<test>.html` for a landscape) with figures; `--out DIR` chooses another folder | container or host |
| `all CASE` | `pair`, `run both` and `report` in turn | container |

Run them inside the built container's shell (`./run_docker.sh --ubuntu`, then `cd /ats-helper`), or from the
host with `--container NAME` (the name or ID is in `.docker/container.json`; the container must be running).
The image has the Python packages and the build provides the `exodus` wrapper `pair` needs; on the host `pair`
and `report` need `tools/requirements.txt` and an `exodus` wrapper of your own.

A run passes only if it reached its end time, exited normally and has no EcoSIM `ENDRUN` (EcoSIM exits with
code 0 when it aborts); it is stopped on a collapsing timestep, at the wall-clock or at the log-size limit.

```bash
# inside the container's shell, in /ats-helper (or add --container NAME from the host)
python3 tools/ats_pairs.py pair cases/pft_tests --dry-run          # what would be matched, or why an input is refused
python3 tools/ats_pairs.py all  cases/pft_tests --jobs 4           # pair, run both models, report
```

To compare your own input, put `my_input.xml` and its forcing data in `cases/my_case/` and run the same
commands on that folder. The pairs start both models at 274.15 K by default (`--start-temperature`); see
[`tools/README.md`](tools/README.md) for what is read from the input, what is changed and what is refused.
Tests (no model is run): `python3 -m unittest discover -s tests`.

## License

ATS helper is licensed under the [BSD 3-Clause License](LICENSE).
Downloaded Amanzi, ATS, EcoSIM, and other dependencies retain their own licenses.
