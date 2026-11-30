# HFB1a: Radial fracture: viscosity-dominated propagation and shut-in

Problem description: [HFB1a.pdf](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/blob/main/benchmarks/HFB1a/HFB1a.pdf) in the organizer repository. Workflow, conventions and definitions: [../WORKFLOW.md](../WORKFLOW.md).

## Physics

Viscosity-dominated (M) regime during injection (τ ≤ 3e-6); the fracture keeps growing during the 120 min shut-in.

| Parameter | Value | XML |
|---|---|---|
| Young's modulus E, Poisson ratio ν | 25 GPa, 0.2 | base: `ElasticIsotropic rock` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| σx, σz | 27, 31 MPa | base: `rock_stress` components 0, 2 |
| σy | 22 MPa | base: `rock_stress` component 1 |
| K_Ic | 0.5 MPa·√m | base: `SurfaceGenerator initialRockToughness` |
| Viscosity μ | 0.1 Pa·s | base: `CompressibleSinglePhaseFluid water` |
| Injection Q(t) (total) | 0.01 m³/s on [0, 3600] s; 0 m³/s on [3600, 10800] s | base: `TableFunction injectionRate`; deck: `SourceFlux scale` |

## Baseline numerical setup (free to change)

- Symmetric deck `HFB1a_symmetric.xml`: one quarter of the domain (x ≥ 0, z ≥ 0; symmetry factor 4), 92,160 hexahedra; full deck `HFB1a_full.xml`: 368,640 hexahedra.
- Refined zone (separable plane, Box `core`): |x| ≤ 128 m, |z| ≤ 128 m, elements 4 m × 4 m.
- Domain extent: |x| ≤ 608 m, |y| ≤ 496 m, |z| ≤ 608 m (4 doubling blocks beyond the refined zone; see [WORKFLOW.md](../WORKFLOW.md) section 3, Mesh).
- Seed crack: 2 elements in each in-plane direction from the injection point; source: 1 element in each direction.
- Residual hydraulic aperture 2e-05 m; contact penalty 1e+13 Pa/m.
- Time steps (`forceDt`): 0.25 s on [0, 0.5] s, 0.5 s on [0.5, 1.5] s, 1 s on [1.5, 60] s, 5 s on [60, 600] s, 15 s on [600, 3600] s, 5 s on [3600, 3720] s, 30 s on [3720, 10800] s.

## Sensitivity study

The study varies one parameter at a time around the baseline (`HFB1a_symmetric.xml`). Each parameter is an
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
CASE=HFB1a MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="2e-5 1e-5" \
  MEAN_PERM_COEFF="0.6 0.8 0.9" FAR_FIELD_DOUBLINGS="4 5 6" SYMMETRY_CHECK=1 ./runStudy.sh
```

## Final chosen parameters

Fill in the chosen values from the sensitivity report (`results/<CASE>/SensitivityStudy/report.md`).

| Parameter | Baseline | Chosen |
|---|---|---|
| Element size (refined zone) | 4 m |  |
| Time step | deck schedule (×1) |  |
| Residual hydraulic aperture | 2e-05 m |  |
| `meanPermCoefficient` | 0.8 |  |
| Far-field doubling blocks | 4 |  |
| Symmetric vs full deck | symmetric |  |
