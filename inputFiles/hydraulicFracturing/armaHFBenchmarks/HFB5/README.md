# HFB5: 2008 CSIRO laboratory experiment with 3 stress layers (zero toughness)

Problem description: [HFB5.pdf](https://gitlab.epfl.ch/geoenergylab/arma_hf_benchmarks/-/blob/main/benchmarks/HFB5/HFB5.pdf) in the organizer repository. Workflow, conventions and definitions: [../WORKFLOW.md](../WORKFLOW.md).

## Physics

**Experimental.** Laboratory scale (CSIRO experiment). Zero toughness approximated by K_Ic = 1e4 Pa·√m (0.01 MPa·√m); verify that a lower value does not change the results and state the value in the code description. Local closure through frictionless penalty contact (1e14 Pa/m). Very viscous fluid (30 Pa·s). The 665 s snapshot is not on the 2 s history grid and has its own output events. Layers are stacked in z (benchmark axes, z vertical), so the layer sets are z-slabs and the interfaces z = ±H/2 are mesh node planes; no axis transform is needed.

| Parameter | Value | XML |
|---|---|---|
| Young's modulus E, Poisson ratio ν | 3.3 GPa, 0.4 | base: `ElasticIsotropic rock` (`defaultYoungModulus`, `defaultPoissonRatio`) |
| σx, σz | 27, 31 MPa | base: `rock_stress` components 0, 2 |
| σy (upper / payzone / lower) | 11.2 / 7 / 5 MPa | base: `sigma_yy_<layer>` on sets `layer_<layer>` |
| K_Ic | 0.01 MPa·√m | base: `SurfaceGenerator initialRockToughness` |
| Viscosity μ | 30 Pa·s | base: `CompressibleSinglePhaseFluid water` |
| Payzone height H | 0.05 m | deck: layer Boxes, mesh block boundaries at ±H/2 |
| Injection Q(t) (total) | 9e-10 m³/s on [0, 31] s; 6.5e-09 m³/s on [31, 151] s; 2.3e-09 m³/s on [151, 700] s | base: `TableFunction injectionRate`; deck: `SourceFlux scale` |

## Baseline numerical setup (free to change)

- Symmetric deck `HFB5_symmetric.xml`: one half of the domain (x ≥ 0; symmetry factor 2), 368,640 hexahedra; full deck `HFB5_full.xml`: 737,280 hexahedra.
- Refined zone (separable plane, Box `core`): |x| ≤ 0.175 m, z ∈ [-0.225, 0.075] m, elements 0.003125 m × 0.003125 m (16 elements across the payzone).
- Domain extent: |x| ≤ 0.55 m, |y| ≤ 0.3875 m, z ∈ [-0.6, 0.45] m (4 doubling blocks beyond the refined zone; see [WORKFLOW.md](../WORKFLOW.md) section 3, Mesh).
- Seed crack: 2 elements in each in-plane direction from the injection point; source: 1 element in each direction.
- Residual hydraulic aperture 2e-07 m (lowered from 2e-06 m: at 2 µm the seed fluid was 69% of the injected volume at 2 s); contact penalty 1e+15 Pa/m.
- Time steps (`forceDt`): 0.015625 s on [0, 0.03125] s, 0.03125 s on [0.03125, 0.09375] s, 0.0625 s on [0.09375, 0.21875] s, 0.125 s on [0.21875, 0.46875] s, 0.25 s on [0.46875, 10] s, 1 s on [10, 700] s.

## Sensitivity study

The study varies one parameter at a time around the baseline (`HFB5_symmetric.xml`). Each parameter is an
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

Two more numerical choices of this case need checking; the scripts have no option for them yet, so
they need a hand-edited copy of the deck:

- toughness: the problem description has zero toughness; the deck uses 1e4 Pa·√m (baseline), to be
  compared with lower values, e.g. 5e3 Pa·√m;
- contact penalty: 1e15 Pa/m (baseline) and 1e14 Pa/m.

Example, all parameters:

```bash
CASE=HFB5 MESH_LEVELS="2 1 0.5" DT_LEVELS="2 1 0.5" DEFAULT_APERTURE="2e-07 1e-07" \
  MEAN_PERM_COEFF="0.6 0.8 0.9" FAR_FIELD_DOUBLINGS="4 5 6" SYMMETRY_CHECK=1 ./runStudy.sh
```

## Final chosen parameters

Fill in the chosen values from the sensitivity report (`results/<CASE>/SensitivityStudy/report.md`).

| Parameter | Baseline | Chosen |
|---|---|---|
| Element size (refined zone) | 3.125 mm |  |
| Time step | deck schedule (×1) |  |
| Residual hydraulic aperture | 2e-07 m |  |
| `meanPermCoefficient` | 0.8 |  |
| Far-field doubling blocks | 4 |  |
| Symmetric vs full deck | symmetric |  |
| Toughness stand-in | 1e4 Pa·√m |  |
| Contact penalty | 1e15 Pa/m |  |
