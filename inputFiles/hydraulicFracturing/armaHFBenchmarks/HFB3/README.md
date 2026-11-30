# HFB3: Height containment with line-source injection and shut-in

Problem description: [HFB3.pdf](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/blob/main/benchmarks/HFB3/HFB3.pdf) in the organizer repository. Workflow, conventions and definitions: [../WORKFLOW.md](../WORKFLOW.md).

## Physics

Height containment by stress and toughness barriers; line source over the payzone (Box `source` spans |z| ≤ H/2 and one element in x). Toughness per layer through the `K_IC_ij` fields (`initialRockToughness = -1`). Square in-plane elements (hx = hz = 0.625 m). Layers are stacked in z (benchmark axes, z vertical), so the layer sets are z-slabs and the interfaces z = ±H/2 are mesh node planes; no axis transform is needed. All nine `K_IC_ij` components are set per layer, which for faces in y = 0 gives the same face toughness as `initialRockToughness`; a tip node on a layer interface takes the smaller toughness of its adjacent faces.

| Parameter | Value | XML |
|---|---|---|
| Young's modulus E, Poisson ratio ν | 25 GPa, 0.2 | base: `ElasticIsotropic rock` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| σx, σz | 27, 31 MPa | base: `rock_stress` components 0, 2 |
| σy (upper / payzone / lower) | 14 / 10 / 14 MPa | base: `sigma_yy_<layer>` on sets `layer_<layer>` |
| K_Ic (upper / payzone / lower) | 6 / 1.2 / 6 MPa·√m | base: `KIC_ij_<layer>` fields, `initialRockToughness = -1` |
| Viscosity μ | 0.001 Pa·s | base: `CompressibleSinglePhaseFluid water` |
| Payzone height H | 10 m | deck: layer Boxes, mesh block boundaries at ±H/2 |
| Injection Q(t) (total) | 0.002 m³/s on [0, 1200] s; 0 m³/s on [1200, 2400] s | base: `TableFunction injectionRate`; deck: `SourceFlux scale` |

## Baseline numerical setup (free to change)

- Symmetric deck `HFB3_symmetric.xml`: one quarter of the domain (x ≥ 0, z ≥ 0; symmetry factor 4), 668,160 hexahedra; full deck `HFB3_full.xml`: 2,672,640 hexahedra.
- Refined zone (separable plane, Box `core`): |x| ≤ 280 m, |z| ≤ 12.5 m, elements 0.625 m × 0.625 m.
- Domain extent: |x| ≤ 355 m, |y| ≤ 77.5 m, |z| ≤ 87.5 m (4 doubling blocks beyond the refined zone; see [WORKFLOW.md](../WORKFLOW.md) section 3, Mesh).
- Seed crack: payzone height × 2 elements in x; line source: payzone height × 1 element in x.
- Residual hydraulic aperture 1e-05 m; contact penalty 1e+13 Pa/m.
- Time steps (`forceDt`): 0.125 s on [0, 0.25] s, 0.25 s on [0.25, 0.75] s, 0.5 s on [0.75, 30] s, 5 s on [30, 1200] s, 2.5 s on [1200, 1260] s, 10 s on [1260, 2400] s.

## Sensitivity study

The study varies one parameter at a time around the baseline (`HFB3_symmetric.xml`). Each parameter is an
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
CASE=HFB3 MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="1e-05 5e-06" \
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
