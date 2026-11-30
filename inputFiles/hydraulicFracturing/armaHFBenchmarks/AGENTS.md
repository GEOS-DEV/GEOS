# Agent brief: ARMA HF benchmarks in GEOS

## Purpose

GEOS is taking part in the 2026-27 ARMA hydraulic fracture benchmark exercise. The goal is to
produce, for each of the nine cases, a converged GEOS calculation converted to the organizer's
`CASE.json`, checked and ready to upload. The deadline for the 2027 ARMA paper is
**January 15, 2027**.

## Where things are

| What | Where |
|---|---|
| Decks, docs, tools (versioned) | this folder, `inputFiles/hydraulicFracturing/armaHFBenchmarks/` |
| Organizer repository (upstream) | <https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks>, cloned to `$ARMA_HF_WORKDIR/arma_hf_benchmarks/` |
| Case problem description (physics, observables) | `$ARMA_HF_WORKDIR/arma_hf_benchmarks/benchmarks/<CASE>/<CASE>.pdf` |
| Sampling registry (times, grid, points) | `$ARMA_HF_WORKDIR/arma_hf_benchmarks/tools/export_cases.json` |
| JSON format rules | `$ARMA_HF_WORKDIR/arma_hf_benchmarks/docs/JSON_FORMAT.md` |
| Organizer checker | `$ARMA_HF_WORKDIR/arma_hf_benchmarks/notebooks/check_hf_submission.ipynb` |
| Raw GEOS output | `$ARMA_HF_WORKDIR/runs/<CASE>/<run>/` |
| JSON results, checks, sensitivity reports | `$ARMA_HF_WORKDIR/results/<CASE>/` |

`$ARMA_HF_WORKDIR` defaults to `GEOS_ARMA-HF-Benchmark/` next to the GEOS checkout. Read
[WORKFLOW.md](WORKFLOW.md) before changing decks or tools; it holds every convention.

## Conventions you must keep

- **Axes.** Benchmark axes: the fracture plane is at y = 0 and z is vertical. Decks use SI units;
  the converter writes JSON units (mm, MPa).
- **Deck files.** Each case has `<CASE>_base.xml` (physics only) plus `<CASE>_symmetric.xml`
  and `<CASE>_full.xml` (mesh, Boxes, `SourceFlux` scale = −1000/symmetry factor, events). HFB3
  and HFB4b also have `<CASE>_toughness.xml` (layered `K_IC_ij` fields), included by both decks
  after the base; never include it from the base (setups copy the base into their run folder).
  Keep physics changes in the base (or toughness file) so both decks stay consistent.
- **Baseline.** The committed decks are the baseline inputs. To change them to the parameters chosen
  from a study, use `--update-decks` with one value per parameter (`UPDATE_DECKS=1` in
  `runStudy.sh`); never keep parallel copies. Sensitivity studies are always generated from the
  current baseline, with mesh and time-step levels as factors relative to it.
- **Mesh.**
  - InternalMesh with uniform-spacing blocks only, never bias: the converter rebuilds the fracture
    elements from the node lines.
  - Every block count must stay even, so that mesh level 2 (elements twice as large) works.
  - The injection point and the layer interfaces must be nodes on every level.
  - The far field is N blocks of 4 elements per outer end, each doubling the element size; N is the
    same in every direction (4 in the baseline decks). Change it with
    `--update-decks --farFieldDoublings N`, never by hand. A mesh factor written by `--update-decks`
    multiplies the far-field block counts too (e.g. 8 elements per block); they still count as doublings.
- **Seed and source.** The seed crack (Box `fracture`) covers ≥ 2 elements and the source (Box
  `source`) ≥ 1 element in each in-plane direction from the injection point, on every mesh level.
  `utilities/variants.py` enforces this rule; do not bypass it.
- **Events.**
  - Collection and output events come before the solver events.
  - Report times and injection-rate changes use `targetExactTimestep="1"`.
  - `maxTime` is the end time + 1e-3 s.
- **First time steps.** Each deck's schedule starts with small doubling steps (first step ≈ 2 ×
  the residual fluid volume of the source elements / injection rate). Keep them when changing the
  schedule; after a change of mesh, source box, injection rate or residual aperture, check that
  the first step is still small enough. `DT_LEVELS` scales them like every other step.
- **Residual aperture.** The `apertureTable` value at zero mechanical aperture must equal the
  Fracture `defaultAperture`. Change both together; the scripts refuse a deck where they differ.
- **Separable zone.** The Box `core` is the refined zone. If the converter warns that the
  fracture reached its edge, enlarge the refined zone.

## Commands

All from `scripts/`. `runStudy.sh` and `checkSubmission.sh` wrap these; their options are the
commented variables at the top of each script.

```bash
python runSensitivity.py --case HFB1a --smoke --generate-xml --launch local -n 4 --convert   # smoke run
L="--meshLevels 2 1 0.5 --dtLevels 2 1 0.5"                                                  # setups; parameters not given: baseline
python runSensitivity.py --case HFB1a $L --generate-xml                                       # study decks
python runSensitivity.py --case HFB1a $L --emit-jobs slurm                                    # HPC jobs
python runSensitivity.py --case HFB1a $L --launch local -n 8                                  # or run locally
python runSensitivity.py --case HFB1a $L --convert
python compareSensitivity.py --case HFB1a
python runSensitivity.py --case HFB1a --tag SensitivityStudy_test --max-time 300 --meshLevels 2 1 \
    --generate-xml --launch local -n 6 --convert                                            # cheap chain test
./runCase.sh HFB1a symmetric -n 36
python convertHDF5ToJSON.py --case HFB1a --run Production --copy-to-submission
python checkSubmission.py --case HFB1a
xmllint --schema <GEOS>/src/coreComponents/schema/schema.xsd --noout HFB1a/*.xml
yapf --diff --style <GEOS>/src/yapf.cfg -r scripts                                        # must print nothing
```

## Rules

- Never edit, copy or vendor the organizer repository or its registry. Import its `tools/` at run
  time through `utilities/workspace.py`.
- Never commit run outputs or results. Write them to the user's workspace (`$ARMA_HF_WORKDIR` or `--workdir`).
- Do not commit or push; the user handles git and the PR.
- Keep every XML schema-valid: CI validates all `inputFiles/**/*.xml`.
- Keep every Python file yapf-clean: CI checks `inputFiles/**/*.py`.
- After a change in a case, update that case's `README.md` (parameters, numerical setup, final
  chosen parameters). The status of each case is tracked in the PR description, not in the READMEs.
- Report failures as they are. A passing format check is not evidence of accuracy or convergence.

## Checklist per case

1. Deck matches the PDF: parameters, schedule, layers. Check against the case README table.
2. Sensitivity setups generated and run, either via SLURM or locally.
3. `compareSensitivity.py` report reviewed, level chosen and recorded in the README (Final chosen parameters).
4. Committed deck updated with the final chosen parameters (it is the submitted setup), then the
   production run.
5. JSON converted and copied to the submission folder (`--copy-to-submission`), `checkSubmission.py` clean, organizer notebook run and figures
   inspected.
6. Optional, before step 2: smoke run (workflow test) completes; `checkSubmission.py` reports no issues; the volume
   ratio is ≈ 1 (no leak-off cases); the front is a closed loop.

## Open items

- **HFB2.** Now uses 3D pressure diffusion in the rock (flow in `Domain` and `Fracture`, no poroelastic
  coupling) instead of the Carter sink, which diverged. A 60 s coarse test runs; the smoke run, the
  study and the volume balance (fracture vs rock storage) are still to check.
- **All cases.** The first steps from a closed seed are sensitive to the injected volume per step
  relative to the source residual volume (WORKFLOW.md §3). If a setup fails at cycle 0, make the
  first steps of the deck smaller before raising the residual aperture.
- **HFB5.** Toughness sensitivity (1e4 Pa·√m and lower); contact penalty.
- **All cases.** The element-edge front overestimates the radius by up to one element. Consider a
  tip-asymptote front reconstruction.
- **All cases.** Sensitivity of the results to the residual hydraulic aperture
  (`--defaultAperture`, e.g. the deck value and half of it) and to `meanPermCoefficient`
  (`--meanPermCoeff 0.6 0.8 0.9`), as listed in the HFB1a README.
- **Later.** Register the decks as ATS integrated tests once the setups are stable.
