# HFB2: Radial fracture with fluid exchange and shut-in (3D pressure diffusion in the rock)

Problem description: [HFB2.pdf](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/blob/main/benchmarks/HFB2/HFB2.pdf) in the organizer repository. Workflow, conventions and definitions: [../WORKFLOW.md](../WORKFLOW.md).

## Physics

Fluid exchange with the rock is modeled with the reference model of the problem description: 3D pressure diffusion in the rock, without poroelastic coupling. `SinglePhaseFVM` solves the flow in the rock (`Domain`) and in the fracture together; the rock is a porous medium with a `nullSolid`, so its pore pressure does not act on the mechanics. The fracture fluid is incompressible and the pore fluid compressible (c_f), as in the problem description. Leak-off continues during shut-in and after closure. A pre-injection step ([-1, 0] s, fracture pressure held at p0, no injection) brings the seed crack to the initial pore pressure, since initial conditions are applied before the seed exists; outputs and time-step statistics start at t = 0. Closure uses frictionless penalty contact. Status: a 60 s test on the coarse mesh runs without time-step cuts; the full smoke run and the study are still to do.

| Parameter | Value | XML |
|---|---|---|
| Young's modulus E, Poisson ratio ν | 25 GPa, 0.2 | base: `ElasticIsotropic rock` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| σx, σz | 27, 31 MPa | base: `rock_stress` components 0, 2 |
| σy | 22 MPa | base: `rock_stress` component 1 |
| K_Ic | 1 MPa·√m | base: `SurfaceGenerator initialRockToughness` |
| Viscosity μ | 0.01 Pa·s | base: `CompressibleSinglePhaseFluid water` |
| Injection Q(t) (total) | 0.01 m³/s on [0, 5400] s; 0 m³/s on [5400, 6900] s | base: `TableFunction injectionRate`; deck: `SourceFlux scale` |
| Initial pore pressure p0 | 12 MPa | base: `initialPorePressure` (pressure in `Domain`) |
| Permeability k | 1.02e-15 m² | base: `ConstantPermeability rockPerm` |
| Initial porosity φ0, pore compressibility c_r | 0.2, 5.5e-10 1/Pa | base: `PressurePorosity rockPorosity` |
| Fluid compressibility c_f (pore fluid only) | 4.5e-10 1/Pa | base: `CompressibleSinglePhaseFluid poreFluid` |

## Baseline numerical setup (free to change)

- Symmetric deck `HFB2_symmetric.xml`: one quarter of the domain (x ≥ 0, z ≥ 0; symmetry factor 4), 275,968 hexahedra; full deck `HFB2_full.xml`: 1,103,872 hexahedra.
- Refined zone (separable plane, Box `core`): |x| ≤ 80 m, |z| ≤ 80 m, elements 2 m × 2 m.
- Domain extent: |x| ≤ 320 m, |y| ≤ 263 m, |z| ≤ 320 m (4 doubling blocks beyond the refined zone; see [WORKFLOW.md](../WORKFLOW.md) section 3, Mesh).
- Across the fracture plane (y): 8 elements of 0.125 m around y = 0, then blocks of 6 elements doubling up to the
  in-plane size (2 m at |y| = 23 m), to resolve the pore-pressure diffusion length (about 0.25 m at 30 s and 3.3 m
  at 5400 s, problem description 3.4.1); the far field follows.
- Seed crack: 2 elements in each in-plane direction from the injection point; source: 1 element in each direction.
- Residual hydraulic aperture 1e-05 m; contact penalty 1e+13 Pa/m.
- Time steps (`forceDt`): 0.03125 s on [0, 0.0625] s, 0.0625 s on [0.0625, 0.1875] s, 0.125 s on [0.1875, 0.4375] s, 0.25 s on [0.4375, 0.9375] s, 0.5 s on [0.9375, 30] s, 5 s on [30, 600] s, 15 s on [600, 5400] s, 5 s on [5400, 5520] s, 15 s on [5520, 6900] s.

## Sensitivity study

The study varies one parameter at a time around the baseline (`HFB2_symmetric.xml`). Each parameter is an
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
CASE=HFB2 MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="1e-05 5e-06" \
  MEAN_PERM_COEFF="0.6 0.8 0.9" FAR_FIELD_DOUBLINGS="4 5 6" SYMMETRY_CHECK=1 ./runStudy.sh
```

## Final chosen parameters

Fill in the chosen values from the sensitivity report (`results/<CASE>/SensitivityStudy/report.md`).

| Parameter | Baseline | Chosen |
|---|---|---|
| Element size (refined zone) | 2 m |  |
| Time step | deck schedule (×1) |  |
| Residual hydraulic aperture | 1e-05 m |  |
| `meanPermCoefficient` | 0.8 |  |
| Far-field doubling blocks | 4 |  |
| Symmetric vs full deck | symmetric |  |
