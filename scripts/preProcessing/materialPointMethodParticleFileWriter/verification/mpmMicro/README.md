# Focused PFW/GEOS MPM integration tests

These cases run **the GEOS executable** on tiny PFW-generated particle models,
then compare **actual GEOS tracer and box-average CSVs** to analytical
invariants. They are not replacements for the much broader historical PFW
verification folders or the standalone C++ mapping/contact tests.

## Small cases and the numerical quantity each protects

| Case | Primary capability | Numerical oracle |
| --- | --- | --- |
| `q1_plane` | Native 2D Q1 particle mapping | Free-flight position/velocity, stress, mass, physical thickness |
| `q1_3d` | 3D Q1 mapping | Free-flight position/velocity, stress, mass, physical volume |
| `pic_plane` | PIC update in native plane strain | Same |
| `flip_plane` | FLIP update | Same |
| `xpic_plane` | XPIC order 2 | Same |
| `fmpm_plane` | FMPM order 2 | Same |
| `bspline_plane` | Single-point cubic B-spline map | Same |
| `cpti_plane` | 2D CPTI mapping | Same |
| `cpdi_3d` | 3D CPDI map | Same |
| `pic_3d` | 3D PIC | Same |
| `axisym_q1` | Axisymmetric Q1 | Free-flight, zero hoop stress, **full-ring volume** |
| `axisym_axial` | Axisymmetric CPDI | Same |
| `axisym_cpti` | Axisymmetric CPTI | Same |
| `axisym_near_axis` | Near-axis ring weighting | Same; annulus starts at `r=0` |
| `thickness_half` | Plane strain at physical thickness 0.05 | Material volume matches area × thickness |
| `thickness_double` | Plane strain at physical thickness 0.10 | Material volume doubles relative to same-area model |
| `lbar_sph_zero` | `LBar=1` in an actual MPM time step | Uniform, divergence-free field stays stress free |
| `lbar_volume_zero` | `LBar=2` in an actual MPM time step | Uniform, divergence-free field stays stress free |

Each case uses one small elastic body and a ~10-node-per-direction grid.
Typical particle counts are 16–64, with no prescribed contact, damage or
plasticity. The tests check two persistent tracers, numerical time advancement,
finite values, velocities, position drift, mass drift, zero-stress free flight
and actual physical particle volume. They reject missing or incomplete data.

**These tests do not establish nonlinear L-bar smoothing performance, friction
or slip correctness, thermomechanical consistency, multifield contact, or
axisymmetric energy conservation.** Those require dedicated nontrivial
fixtures/oracles; preexisting tests and the source inventory identify them.

## Run directly with the usual PFW userDefs configuration

```bash
cd scripts/preProcessing/materialPointMethodParticleFileWriter
python3 mpm_vv_suite.py list --case mpmMicro
python3 mpm_vv_suite.py audit
python3 mpm_vv_suite.py fast --local-geos /absolute/path/to/geosx
python3 mpm_vv_suite.py fast --case mpmMicro_axisym_near_axis \
    --local-geos /absolute/path/to/geosx
```

`fast` (and its `micro` alias) is local, serial (one GEOS MPI rank), disables VisIt, and runs its
postprocessors synchronously. It never calls `sbatch` or `flux`. Requires the
normal configured `userDefs_<username>.py` and working PFW Python dependencies
(including `mpi4py`). `--local-timeout` sets the timeout per GEOS run (60 s by
default). `--prepare-only` stages files, but does **not** count as simulation
verification.

To register each micro test separately with CTest, configure with
`-DGEOS_ENABLE_MPM_PFW_MICRO_TESTS=ON`. They are disabled by default so CI
cannot accidentally require a configured PFW userDefs or submit jobs. Then:

```bash
ctest --test-dir <build> -L mpm-pfw --output-on-failure
ctest --test-dir <build> -R '^MPM-PFW-axisym_near_axis$' --output-on-failure
```

The independent, fast CTest `MPM-PFW-input-catalog` and
`MPM-PFW-oracle-contract` validate registration and failure propagation even
without a GEOS executable.

## Coverage audit and meaning of the statuses

```bash
python3 mpm_vv_input_audit.py --csv /tmp/mpm_inputs.csv --json /tmp/mpm_inputs.json
python3 mpm_vv_input_audit.py --require-oracles  # expected nonzero until every gap is closed
```

Every `pfw_input_*.py` in `verification` must have an unambiguous registered
runner or an explicit, nonempty exclusion reason. The audit also checks Python
syntax for active scripts, declared dependencies and folder postprocessor
references. Historical `.mpm_vv_skip_discovery` folders are counted but not
silently reactivated; one incomplete legacy surface-tension input is excluded
individually because it lacks material parameters and has invalid Python.

A generated PNG, CSV, completed job, or successful input generation is not a
numerical validation. In suite reports `passed` requires an explicit `PASS`
numerical-summary JSON. `smoke-only`, `submitted`, `not run`, `failed`, and
`expected-fail` have their literal meanings. Nonzero postprocessor return
codes and explicit `FAIL` results cannot be overwritten by plot generation.

Existing PFW tests without a case-specific numerical oracle are **listed as
coverage gaps**, not falsely marked passed. Replacing their generic plot-based
postprocessors with physics-specific checks remains follow-on work, as do
complete solver MPI/HIP and cross-feature integration regressions.
