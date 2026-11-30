# HFB1c: Radial fracture: viscosity-toughness transition and shut-in

Problem description: [HFB1c.pdf](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/blob/main/benchmarks/HFB1c/HFB1c.pdf) in the organizer repository. Workflow, conventions and definitions: [../WORKFLOW.md](../WORKFLOW.md).

## Physics

Viscosity–toughness transition during injection; arrest expected during the 55 min shut-in.

| Parameter | Value | XML |
|---|---|---|
| Young's modulus E, Poisson ratio ν | 25 GPa, 0.2 | base: `ElasticIsotropic rock` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| σx, σz | 27, 31 MPa | base: `rock_stress` components 0, 2 |
| σy | 22 MPa | base: `rock_stress` component 1 |
| K_Ic | 1.2 MPa·√m | base: `SurfaceGenerator initialRockToughness` |
| Viscosity μ | 0.0043 Pa·s | base: `CompressibleSinglePhaseFluid water` |
| Injection Q(t) (total) | 0.001 m³/s on [0, 5400] s; 0 m³/s on [5400, 8700] s | base: `TableFunction injectionRate`; deck: `SourceFlux scale` |

## Baseline numerical setup (free to change)

- Symmetric deck `HFB1c_symmetric.xml`: one quarter of the domain (x ≥ 0, z ≥ 0; symmetry factor 4), 108,160 hexahedra; full deck `HFB1c_full.xml`: 432,640 hexahedra.
- Refined zone (separable plane, Box `core`): |x| ≤ 72 m, |z| ≤ 72 m, elements 2 m × 2 m.
- Domain extent: |x| ≤ 312 m, |y| ≤ 248 m, |z| ≤ 312 m (4 doubling blocks beyond the refined zone; see [WORKFLOW.md](../WORKFLOW.md) section 3, Mesh).
- Seed crack: 2 elements in each in-plane direction from the injection point; source: 1 element in each direction.
- Residual hydraulic aperture 5e-06 m; contact penalty 1e+13 Pa/m.
- Time steps (`forceDt`): 0.125 s on [0, 0.25] s, 0.25 s on [0.25, 0.75] s, 0.5 s on [0.75, 30] s, 5 s on [30, 600] s, 15 s on [600, 5400] s, 5 s on [5400, 5520] s, 15 s on [5520, 8700] s.

## Sensitivity study

The study varies one parameter at a time around the baseline (`HFB1c_symmetric.xml`). Each parameter is an
option of `scripts/runStudy.sh`; a parameter not set keeps its baseline value (details: [WORKFLOW.md](../WORKFLOW.md)
section 5):

- `MESH_LEVELS`: element-size factors (2 = twice the baseline element size, 0.5 = half of it), at
  the baseline time step;
- `DT_LEVELS`: time-step factors (2 = twice the baseline time step), on the baseline mesh;
- `DEFAULT_APERTURE`: residual hydraulic apertures [m], a numerical regularization (baseline: the
  deck's `defaultAperture`);
- `MEAN_PERM_COEFF`: `meanPermCoefficient` values, a numerical regularization (baseline 0.8);
- `FAR_FIELD_DOUBLINGS`: numbers of far-field doubling blocks, i.e. the domain extent (baseline 4);
- `SYMMETRY_CHECK=1`: the full deck at the baseline level, compared with the symmetric deck.

Example, all parameters:

```bash
CASE=HFB1c MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="5e-06 2.5e-06" \
  MEAN_PERM_COEFF="0.6 0.8 0.9" FAR_FIELD_DOUBLINGS="4 5 6" SYMMETRY_CHECK=1 ./runStudy.sh
```

## Final chosen parameters

Fill in the chosen values from the sensitivity report (`results/<CASE>/SensitivityStudy/report.md`).

| Parameter | Baseline | Chosen |
|---|---|---|
| Element size (refined zone) | 2 m |  |
| Time step | deck schedule (×1) |  |
| Residual hydraulic aperture | 5e-06 m |  |
| `meanPermCoefficient` | 0.8 |  |
| Far-field doubling blocks | 4 |  |
| Symmetric vs full deck | symmetric |  |
