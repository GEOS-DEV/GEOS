# HFB6: Fracture growth across elastic contrasts

Problem description: [HFB6.pdf](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/blob/main/benchmarks/HFB6/HFB6.pdf) in the organizer repository. Workflow, conventions and definitions: [../WORKFLOW.md](../WORKFLOW.md).

## Physics

Elastic contrasts: one CellElementRegion and ElasticIsotropic model per layer (cell blocks named per z-block). Uniform stress and toughness. Domain-size check not available (per-block cell-block names). Layers are stacked in z (benchmark axes, z vertical), so the layer sets are z-slabs and the interfaces z = ±H/2 are mesh node planes; no axis transform is needed. The SurfaceGenerator targets all three layer regions.

| Parameter | Value | XML |
|---|---|---|
| E, ν (upper) | 50 GPa, 0.25 | base: `ElasticIsotropic rock_upper` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| E, ν (payzone) | 25 GPa, 0.2 | base: `ElasticIsotropic rock_payzone` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| E, ν (lower) | 15 GPa, 0.18 | base: `ElasticIsotropic rock_lower` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| σx, σz | 27, 31 MPa | base: `rock_stress` components 0, 2 |
| σy | 10 MPa | base: `rock_stress` component 1 |
| K_Ic | 1.2 MPa·√m | base: `SurfaceGenerator initialRockToughness` |
| Viscosity μ | 0.001 Pa·s | base: `CompressibleSinglePhaseFluid water` |
| Payzone height H | 10 m | deck: layer Boxes, mesh block boundaries at ±H/2 |
| Injection Q(t) (total) | 0.002 m³/s on [0, 1200] s | base: `TableFunction injectionRate`; deck: `SourceFlux scale` |

## Baseline numerical setup (free to change)

- Symmetric deck `HFB6_symmetric.xml`: one half of the domain (x ≥ 0; symmetry factor 2), 931,840 hexahedra; full deck `HFB6_full.xml`: 1,863,680 hexahedra.
- Refined zone (separable plane, Box `core`): |x| ≤ 55 m, z ∈ [-65, 55] m, elements 0.625 m × 0.625 m (16 elements across the payzone).
- Domain extent: |x| ≤ 130 m, |y| ≤ 77.5 m, z ∈ [-140, 130] m (4 doubling blocks beyond the refined zone; see [WORKFLOW.md](../WORKFLOW.md) section 3, Mesh).
- Seed crack: 2 elements in each in-plane direction from the injection point; source: 1 element in each direction.
- Residual hydraulic aperture 1e-05 m; contact penalty 1e+13 Pa/m.
- Time steps (`forceDt`): 0.015625 s on [0, 0.03125] s, 0.03125 s on [0.03125, 0.09375] s, 0.0625 s on [0.09375, 0.21875] s, 0.125 s on [0.21875, 0.46875] s, 0.25 s on [0.46875, 0.96875] s, 0.5 s on [0.96875, 30] s, 5 s on [30, 1200] s.

## Sensitivity study

The study varies one parameter at a time around the baseline (`HFB6_symmetric.xml`). Each parameter is an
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
CASE=HFB6 MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="1e-05 5e-06" \
  MEAN_PERM_COEFF="0.6 0.8 0.9" FAR_FIELD_DOUBLINGS="4 5 6" SYMMETRY_CHECK=1 ./runStudy.sh
```

## Final chosen parameters

Fill in the chosen values from the sensitivity report (`results/<CASE>/SensitivityStudy/report.md`).

| Parameter | Baseline | Chosen |
|---|---|---|
| Element size (refined zone) | 0.625 m |  |
| Time step | deck schedule (×1) |  |
| Residual hydraulic aperture | 1e-05 m |  |
| `meanPermCoefficient` | 0.8 |  |
| Far-field doubling blocks | 4 |  |
| Symmetric vs full deck | symmetric |  |
