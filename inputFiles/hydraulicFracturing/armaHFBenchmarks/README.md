# ARMA hydraulic fracture benchmarks 2026-27 (GEOS)

GEOS inputs and tools for the ARMA Technical Committee on Hydraulic Fracturing benchmark exercise:
nine single planar fracture cases (HFB1a to HFB6). Each case is submitted as one checked `CASE.json`
in the organizer's format. The submission deadline is **January 15, 2027**.

The problem descriptions, sampling registry, JSON examples and checking notebook come from the organizers'
repository, [arma_hf_benchmarks](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks). [WORKFLOW.md](WORKFLOW.md) describes the
modeling workflow, the conventions and how GEOS outputs map to the JSON observables.
[AGENTS.md](AGENTS.md) is a task brief for coding agents.

## Cases

| Case | Description | Deck | Symmetric deck |
|---|---|---|---|
| [HFB1a](HFB1a/README.md) | Radial, viscosity dominated, shut-in | runnable | quarter (x, z ≥ 0) |
| [HFB1b](HFB1b/README.md) | Radial, toughness dominated | runnable | quarter |
| [HFB1c](HFB1c/README.md) | Radial, viscosity–toughness transition, shut-in | runnable | quarter |
| [HFB2](HFB2/README.md) | Radial with fluid exchange, shut-in | runnable, being tested (3D pressure diffusion in the rock) | quarter |
| [HFB3](HFB3/README.md) | Height containment, line source, shut-in | runnable | quarter |
| [HFB4a](HFB4a/README.md) | Symmetric stress barriers | runnable | quarter |
| [HFB4b](HFB4b/README.md) | Asymmetric toughness and stress barriers | runnable | half (x ≥ 0) |
| [HFB5](HFB5/README.md) | CSIRO laboratory experiment, 3 stress layers | experimental (zero toughness, contact) | half |
| [HFB6](HFB6/README.md) | Elastic contrasts | runnable | half |

Each case folder holds:

- `<CASE>_base.xml`: physics only;
- `<CASE>_symmetric.xml`: the production deck;
- `<CASE>_full.xml`: the full-domain symmetry check;
- `sensitivityCheck.json`: the sensitivity-report criteria (tolerance, metrics, metric comparison times) and the smoke run;
- `README.md`: the parameter table, baseline numerical setup and chosen level.

## Folder layout

```text
armaHFBenchmarks/
├── README.md, WORKFLOW.md, AGENTS.md, CLAUDE.md
├── HFB1a/ … HFB6/           decks, sensitivityCheck.json, README.md per case
└── scripts/
    ├── runStudy.sh           smoke run / sensitivity study of a case (all options as commented variables)
    ├── checkSubmission.sh    convert, check, copy to submission (all options as commented variables)
    ├── runCase.sh            run a deck into the workspace
    ├── convertHDF5ToJSON.py  GEOS HDF5 output → organizer JSON
    ├── checkSubmission.py    organizer reader and registry checks
    ├── runSensitivity.py     generate, launch or emit (SLURM) and convert mesh/time-step setups
    ├── compareSensitivity.py convergence report, recommended level
    ├── metadata_template.json
    └── utilities/            deck parsing, HDF5 reading, geometry, front, sampling, metadata, setup generation
```

Run outputs and results go to a workspace of your choice, `$ARMA_HF_WORKDIR` or `--workdir`. The
default is `../GEOS_ARMA-HF-Benchmark` next to the GEOS checkout. The workspace also holds the
organizer clone in `arma_hf_benchmarks/` (or pass `--arma-repo`). See the Quick start below to
set up the workspace and clone the organizer repository. Nothing a run produces is committed in the
GEOS repo.

## Quick start

```bash
export ARMA_HF_WORKDIR=/path/to/GEOS_ARMA-HF-Benchmark
git clone https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks.git $ARMA_HF_WORKDIR/arma_hf_benchmarks
mkdir -p $ARMA_HF_WORKDIR/results
cp scripts/metadata_template.json $ARMA_HF_WORKDIR/results/metadata_team.json   # then fill it in
cd scripts
SMOKE=1 ./runStudy.sh                    # smoke run of HFB1a: generate, run, convert
RUN=Smoke ./checkSubmission.sh           # check its JSON
```

`runStudy.sh` (smoke run, sensitivity study) and `checkSubmission.sh` (convert, check, copy to submission) are
high-level shell scripts that wrap the Python scripts. Together they run the whole workflow, so
there is normally no need to call the Python scripts directly. Every option is a commented variable at the
top of the shell, which you can edit or override from the shell (`CASE=HFB1b NP=8 ./runStudy.sh`,
`DRY_RUN=1` to print the Python commands they would run, without running them).

## Requirements

- A GEOS build: `runCase.sh` looks for `build-*/bin/geosx`, or you can set `GEOS_BIN` or pass `--geos`.
- An MPI launcher: `mpirun` by default; set `MPIRUN` or pass `--mpirun`.
- Python 3.10+ with numpy, h5py and matplotlib.
- The organizer repository, cloned from <https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks> into `$ARMA_HF_WORKDIR/arma_hf_benchmarks` (or pass `--arma-repo`).
