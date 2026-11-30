# ARMA HF benchmarks with GEOS: modeling workflow

This is the reference for how the GEOS decks are built, run, converted to the organizer
JSON, and checked for mesh and time-step convergence. Commands are given relative to the `scripts/`
folder (`inputFiles/hydraulicFracturing/armaHFBenchmarks/scripts`).

## 1. Layout

The GEOS repository holds the baseline inputs (the committed XML decks), tools and docs only. Run outputs and results go to a workspace of your choice, set with `ARMA_HF_WORKDIR` at the top of `runStudy.sh` and `checkSubmission.sh` (default: `GEOS_ARMA-HF-Benchmark`). See the [Quick start](README.md#quick-start) to set it up.
For your reference, an example work directory:

```text
$ARMA_HF_WORKDIR/
│
├── arma_hf_benchmarks/            organizer clone: PDFs, registry tools/export_cases.json, tools/, notebooks/
│
├── runs/<CASE>/<run>/             raw GEOS output
│   │
│   ├── <CASE>.xml                 exact input of the run
│   │
│   ├── run_info.json              run record: parameter settings for sensitivity tests, GEOS version, MPI ranks, CPU, wall time, exit code
│   │
│   ├── geos.log                   run log
│   │
│   ├── fracture_fields.hdf5       elementAperture, pressure, elementArea, hydraulicAperture (+ elementCenter) at report times
│   │
│   └── vtkOutput.pvd, vtkOutput/  fracture surface at every 4th history time (only with VTK_OUTPUT=1)
│
└── results/                       curated deliverables
    │
    ├── metadata_team.json         modeler, affiliation, hardware, copied into the metadata of every <CASE>.json for submission
    │
    └── <CASE>/
        │
        ├── <CASE>.json            to submit: the result file uploaded to the organizers
        │
        ├── check.txt              internal: report of `checkSubmission.sh`
        │
        └── SensitivityStudy/      internal: setup JSONs, report.md, metrics.csv, plots/ for sensitivity tests
```

Here `<run>` is `Production` (the run to submit), `Smoke` or `SensitivityStudy/<setup>`.

> [!WARNING]
> **DO NOT COMMIT run outputs and results in GEOS!**

The organizers handle permission to publish separately. Keep `results/` in a private GitHub
repository in the GEOS-DEV organization if it needs versioning or sharing.

## 2. Workflow per case

`runStudy.sh` (smoke run, sensitivity study) and `checkSubmission.sh` (convert, check, copy to submission) run
every step below. Their options are commented variables at the top of each shell, which you can
edit or override from the shell. The Python commands they call are listed in [AGENTS.md](AGENTS.md#commands).

```bash
CASE=<CASE> MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" ./runStudy.sh  # 2. sensitivity study (section 5)
./runCase.sh <CASE> symmetric -n 36                                  # 4. production run
CASE=<CASE> COPY_TO_SUBMISSION=1 ./checkSubmission.sh                # 5. convert, check, copy to submission
```

1. **Read the problem description**, `benchmarks/<CASE>/<CASE>.pdf` in the
   [organizer repository](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/tree/main/benchmarks). The case
   `README.md` has a parameter table, with the XML attribute that sets each value.
2. **Sensitivity study** (details in section 5): specify the values to test for the numerical
   parameters (element size, time step, residual aperture, …); `runStudy.sh` generates, runs,
   converts and compares them. Choose a value for each and record it in the case README (Final
   chosen parameters), e.g. [HFB1a/README.md](HFB1a/README.md).
3. **Update the deck** with the final chosen parameters, so that the committed deck is always the
   submitted setup. Give one value per parameter, in the same units as the study; parameters not
   given stay as they are:

   ```bash
   CASE=<CASE> UPDATE_DECKS=1 MESH_LEVELS=0.5 DEFAULT_APERTURE=1e-5 ./runStudy.sh
   ```

   This rewrites the committed `<CASE>_base.xml`, `<CASE>_symmetric.xml` and `<CASE>_full.xml` in
   `inputFiles/hydraulicFracturing/armaHFBenchmarks/<CASE>/`, which become the new baseline. Update
   the case README (Baseline numerical setup), and check that the first time steps are still small
   enough (section 3). **Make sure every chosen value has been tested in the sensitivity study.**
4. **Production run** with the updated deck. If the study already ran this setup, you can reuse
   that run instead (step 5).

   ```bash
   ./runCase.sh <CASE> symmetric -n 36    # -> runs/<CASE>/Production (36 MPI ranks; use full for the full deck)
   ```

5. **Convert, check, copy to submission**: converts the production run to `results/<CASE>/<CASE>.json` (version,
   hardware and wall time for the metadata come from `run_info.json`), checks it, and copies it to
   the organizer's `submission/json/` (`COPY_TO_SUBMISSION=1`):

   ```bash
   CASE=<CASE> COPY_TO_SUBMISSION=1 ./checkSubmission.sh    # production run (runs/<CASE>/Production)
   ```

   If the run files already exist for the production setup, i.e. the study ran a setup with all the
   final chosen parameters together in `runs/<CASE>/SensitivityStudy/<setup>`, use that run instead, so no extra production run is needed again:

   ```bash
   CASE=<CASE> RUN=SensitivityStudy/<setup> COPY_TO_SUBMISSION=1 ./checkSubmission.sh
   ```

   Other options of `checkSubmission.sh`: `CONVERT=0` checks an existing JSON without converting
   again, and `COMMENTS="…"` adds text to the metadata comments.
6. **Organizer notebook**: run `notebooks/check_hf_submission.ipynb` on the JSON and inspect every
   figure. The organizers require this.
7. **Submit** the checked `<CASE>.json` to the team's private OneDrive folder before
   **January 15, 2027**.

### Smoke run to test the workflow (optional)

A quick test of the whole workflow before the sensitivity study: the deck runs and its output
converts to a valid submission JSON. It uses a coarse mesh, large time steps and a truncated end
time (set by `smoke` in `sensitivityCheck.json`). It is only a sanity check and is never copied to
the submission folder.

```bash
CASE=<CASE> SMOKE=1 ./runStudy.sh                      # generate, run, convert
CASE=<CASE> RUN=Smoke CONVERT=0 ./checkSubmission.sh   # check the JSON
```

The check covers format and metadata, every registry time and grid point present, and the fracture
volume close to the injected volume. It says nothing about accuracy; that is the sensitivity
study's job.

## 3. Modeling choices

- **Axes.** Use the benchmark axes directly: the fracture plane is at y = 0.
- **Decks.** Each case has these files:
  - `<CASE>_base.xml` holds the physics: solvers, materials, in-situ stress, toughness, the
    injection schedule `injectionRate` (registry rates, total for the full fracture), Tasks and
    Outputs.
  - `<CASE>_symmetric.xml` is the production default. It models x ≥ 0, plus z ≥ 0 when the case
    is also symmetric about z = 0.
  - `<CASE>_full.xml` models the whole domain and is used once per case as a symmetry check.
  - `<CASE>_toughness.xml` (HFB3, HFB4b only) holds the layered toughness (`K_IC_ij` fields).

  Each of the two decks has its own mesh, geometry sets, `SourceFlux` scaling and events;
  everything else comes from the shared `<CASE>_base.xml` (and `<CASE>_toughness.xml`).
- **Mesh.** The mesh is an InternalMesh with multiple **uniform-spacing blocks (no bias)**.
  - A refinement zone of `hx × hz` elements. It must cover the entire fracture at all times, and all
    the reporting points requested by the organizers. The converter script called by
    `checkSubmission.sh` warns if the fracture front reaches the bounds of this zone.
  - Across the fracture plane (y axis): 4 elements of size min(hx, hz) on each side of the plane.
  - Outward from the refinement zone: N blocks (set by `FAR_FIELD_DOUBLINGS`; N = 4 in the baseline deck),
    each with 4 uniformly spaced elements, extend along all axes to the domain boundaries. The
    element size of each block is double that of the previous one.
  - This layout is the baseline choice and can be modified, as long as the injection point and the
    layer interfaces stay on nodes.
- **Seed crack and source.** On every mesh level:
  - the seed crack covers **at least 2 elements in each in-plane
    direction** from the injection point;
  - the injection (`source`) covers **at least 1 element in each direction** (2×2 elements in the full deck).

  A line source (source box taller than width, HFB3) keeps its height. `runStudy.sh` refuses any setup that breaks the rule.
- **In-situ stress.** `rock_stress` is initialized with GEOS's tension-positive sign.
- **Toughness.** `SurfaceGenerator initialRockToughness` with the node-based criterion
  (`nodeBasedSIF = 1`).
- **Fluid.** `CompressibleSinglePhaseFluid` with compressibility 0, as
  specified, with ρ = 1000 kg/m³. The sensitivity report compares net pressures p − σy, with σy read from the sigma_yy stress. The submission reports absolute pressure.
- **Flow regularization (residual aperture).** The hydraulic aperture equals the mechanical
  aperture once the latter exceeds the residual hydraulic aperture w_res (`defaultAperture`, value
  in the case README). Below that it follows the `apertureTable`. The table value at zero must
  equal `defaultAperture`. Keep w_res at about 1% or less of the typical opening; its influence is
  checked with `DEFAULT_APERTURE`. State the value in the code description.
- **Transmissibility averaging.** `meanPermCoefficient = 0.8` blends harmonic (80%) and arithmetic
  (20%) averaging between fracture elements, so fluid can enter newly created elements. With the
  pure harmonic default (1.0) most cases do not propagate. Its influence is checked with
  `MEAN_PERM_COEFF`. State it in the code description.
- **Contact.** Closure uses `FrictionlessContact` with a penalty stiffness
  `contactPenaltyStiffness` of at least 100 E/h, with E the largest Young's modulus and h the
  smallest element size studied (value in the case README).
- **Time stepping.**
  - Piecewise-constant `forceDt` schedule, refined at injection start and after shut-in. It starts
    with a small time step that doubles every two steps up to the regular one (the first step
    injects ≈ 2 × the residual fluid volume of the source elements), since a larger first step can
    diverge. In the sensitivity study, `DT_LEVELS` scales all steps, including the first ones. With
    `DT_LEVELS` > 1, a finer mesh or a smaller residual aperture, the first step may become too
    large and need to be reduced manually in the deck.
  - Report times and injection-rate changes are run exactly at `targetExactTimestep`.

## 4. GEOS output → JSON observables

| JSON entry | GEOS source and definition |
|---|---|
| `fracture_fronts` | Outer boundary of the open elements (aperture > `OPEN_TOL` of `checkSubmission.sh`, default 0) along element edges, mirrored to the full plane, as per the organizer format requirement. An empty array `[]` is written after full fracture closure. |
| `spatial_fields` | Opening: `elementAperture` [mm]; pressure: fluid `pressure` [MPa, absolute]. Reported at the grid points required by the organizers, as the value of the element containing each point. Outside the fracture front, the organizer reader zeros the opening and sets the pressure to `null`. |
| `time_histories.points` | Same field variables, at the observation points and every history time. |
| `fracture_volume` | Σ `elementAperture` × `elementArea` over open elements × symmetry factor. |
| `fracture_dimensions` | Layered cases only (HFB3–6). From the edges of the open fracture elements, with x_min, x_max, z_min, z_max their extreme coordinates (injection point at x = z = 0): half-length `L_max = (x_max − x_min)/2`; half-height `h_max = (z_max − z_min)/2` (HFB3, HFB4a); or the extents above and below the injection point, `h_top = z_max` and `h_bot = −z_min` (HFB4b, HFB5, HFB6). |
| `metadata` | Version and commit from `git describe`; wall time from `runCase.sh`; time-step count, min/max and final time from `geos.log`; mesh sizes from the node lines; unknowns from the last DOF table in `geos.log`; team fields from `metadata_team.json`. |

Only report times that the run actually reached are written. A truncated or failed run gives a partial
JSON with `simulation_complete = false`. The conversion (`checkSubmission.sh`) prints the ratio of fracture
volume to injected volume (`cumulative_injected_volume` of the organizer tools) as a quick
mass-balance check. It typically sits ~1% above 1 at early times, because of the seed crack and the
initialization of new elements.

## 5. Sensitivity study

The **baseline** is the committed deck `<CASE>_symmetric.xml`. It can be modified (mesh, time
steps, aperture, …), and the study is always generated from its current state. The setups are
given by the study parameters of `runStudy.sh`.
**A parameter you don't set keeps its baseline value**.
Setups always start from the symmetric deck. `<CASE>/sensitivityCheck.json` holds the report
criteria (`tolerance`, `primary_metrics`, `metric_times_s`: the times for comparison) and
the smoke run (`smoke`: element-size and time-step factors, end time).

| `runStudy.sh` | Setups |
|---|---|
| `MESH_LEVELS` | element-size factors: every element size is multiplied by the factor (1 = the baseline, 2 = twice the baseline element size) |
| `DT_LEVELS` | time-step factors: every `forceDt` is multiplied by the factor (1 = the baseline, 2 = twice the baseline time step) |
| `MESH_DT_COMBINATIONS` | `baseline` (default): all input mesh levels at the baseline time step, and all time-step levels on the baseline mesh (5 runs for 3 input mesh levels and 3 input time-step levels, since the baseline run is shared); `all`: every mesh level with every time-step level (9 runs) |
| `DEFAULT_APERTURE` | residual hydraulic apertures [m] at the baseline mesh and time step, setups `<h_ref>_dt1_w<value>`: a copy of the base with `defaultAperture` and `apertureTable` changed |
| `MEAN_PERM_COEFF` | `meanPermCoefficient` values, setups `<h_ref>_dt1_mpc<value>`. Compared from the smallest (most regularized) to the largest; values close to 1 may not propagate (section 3) |
| `FAR_FIELD_DOUBLINGS` | numbers of far-field size doublings N, setups `<h_ref>_dt1_far<N>`. Compared from the smallest to the largest domain |
| `SYMMETRY_CHECK=1` | the full deck at the baseline level, setup `full_<h_ref>_dt1` |

- Setup folders are named by the element size in the refinement zone and the multiplier on the baseline time
  steps, e.g. `h8m_dt1` (`MESH_LEVELS=2`), `h4m_dt0.5` (`DT_LEVELS=0.5`), `h5x2.5m_dt1` (hx × hz),
  `h6.25mm_dt1`.
- To make chosen levels the new baseline (mesh, time step, far field, residual aperture,
  `meanPermCoefficient`), run `UPDATE_DECKS=1` with one value per parameter (section 2, step 3).
- `PRINT_SETUPS=1` lists the setups the current settings produce, without writing or running.

A full study of one case, as run so far:

```bash
CASE=HFB1a MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="2e-5 1e-5" \
  MEAN_PERM_COEFF="0.6 0.8 0.9" FAR_FIELD_DOUBLINGS="4 5 6" SYMMETRY_CHECK=1 ./runStudy.sh
```

`GENERATE=1` in `runStudy.sh` adds the setups to `results/<CASE>/<STUDY_TAG>/study.json`, which the
sensitivity report (`report.md`) reads, so a study can be built in batches in the same study folder
(`STUDY_TAG`, `SensitivityStudy` by default). 

Each call runs and converts only the setups given in
that call, but the report always covers all the setups of the study folder. For example, a mesh
study first, then a time-step study added to it:

```bash
CASE=HFB1a MESH_LEVELS="2 1" ./runStudy.sh                                             # mesh: 8 and 4 m elements
CASE=HFB1a DT_LEVELS="1 0.5" ./runStudy.sh                                             # time step: x1 (already run, kept) and x0.5
CASE=HFB1a MESH_LEVELS="2 1" DT_LEVELS="1 0.5" GENERATE=0 LAUNCH_RUNS=0 ./runStudy.sh  # no runs: convert and compare the finished ones
```

To start a study from scratch, use a new `STUDY_TAG` or delete its folders in `runs/` and `results/`.

The report (`COMPARE` stage) compares each level with the next one, e.g. 8 m elements with 4 m, and
4 m with 2 m. It compares the results (e.g. pressure, opening, fracture volume and front) at the times listed in `metric_times_s` of `sensitivityCheck.json` (e.g.
HFB1a: 900, 3600 and 10800 s).
the seed crack. The report has one table per time with:

- the relative difference |a − b| / |b| of each primary metric: fracture volume, opening and net
  pressure at P01 (the injection point, x = z = 0), and the fracture size;
- the front mismatch: the area covered by only one of the two fractures (inside one front but not
  the other), divided by the area of the finer level's fracture (0 = identical fronts);
- the relative L2 difference of the opening field over the reporting grid.

The submitted level is the coarsest one whose difference with the next finer level is within
`tolerance` on every primary metric (set in `sensitivityCheck.json`, e.g. 2%). Record it in the case README (Final chosen parameters).
