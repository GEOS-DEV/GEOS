# MPM PFW fast regression suite

`mpm_vv_suite.py` validates **ParticleFileWriter (`pfw_input_*.py`) cases**.
It does not compile or execute `src/coreComponents/.../unitTests` tests. Those
remain a separate GEOS/CTest facility and are not part of this runner.

## Run quick PFW simulations with numerical postprocessing

From `scripts/preProcessing/materialPointMethodParticleFileWriter`:

```sh
python3 mpm_vv_suite.py fast --local-geos /absolute/path/to/geosx
python3 mpm_vv_suite.py fast --case axisym_near_axis --local-geos /absolute/path/to/geosx
python3 mpm_vv_suite.py fast --case pic_plane --local-geos /absolute/path/to/geosx
```

Alternatively, export `GEOS_EXECUTABLE=/absolute/path/to/geosx` (or put `geosx`
in `PATH`) and run `python3 mpm_vv_suite.py fast`. `micro` is an alias for
`fast`, retained for compatibility with the existing PFW CTest registrations.

The curated `verification/mpmMicro` folder contains the quick cases. Each
case runs the actual PFW input generator, executes the resulting GEOS deck on
one rank and runs its case-specific numerical postprocessor. The fast command
**requires** both a successful executable run and a matching `PASS` result in
`output/<case_id>/<case_id>_summary.json`; missing/malformed/failed results
produce nonzero suite exit status. The machine-readable aggregate is written
to `verification/verification_suite_report/verification_fast_pfw_results.json`.

`--prepare-only` stages files without executing GEOS or checking numerical
results and is **not** considered solver validation. The fast action never
submits Slurm/Flux jobs, runs VisIt, or launches C++ unit tests.

To run a larger legacy PFW verification case, select it explicitly with the
regular `run` action:

```sh
python3 mpm_vv_suite.py list --suite verification
python3 mpm_vv_suite.py run --case expandingBar --force
```

The remaining legacy verification cases can be listed with
`python3 mpm_vv_suite.py list --suite verification`.
