# Particle surface measure, convection, and CZ activation areas

**Patch target:** `GEOS-mpm(5)` with `GEOS_mpm_thermal_merge_stage1.patch` and
`GEOS_mpm_thermal_inline_helpers_fix.patch` already applied. This is a follow-up
patch to that specific merged snapshot, not to an unmodified `mpm` checkout.

## PFW inputs

Include `SurfaceFlag`, `SurfaceNormal`, `SurfacePosition`, `SurfaceArea`, and
`ConvectionCoefficient` in `pfw['particleFileFields']`. `SurfaceArea` requires
both surface vector fields. For example:

```python
pfw['particleFileFields'] = [
    'MaterialType', 'ContactGroup', 'SurfaceFlag',
    'SurfaceNormal', 'SurfacePosition', 'SurfaceArea',
    'ConvectionCoefficient', 'Temperature', 'CZTag',
]
pfw['surfaceRefinementMethod'] = 'simplex'  # or 'cartesian', 'hexTet'
pfw['surfaceRefinementLevel'] = 2
pfw['thermal'] = {'enabled': 1, 'ambientTemperature': 293.15}

# A geometry object can provide spatially variable h in units of W/(m^2 K)
# when using SI geometry, or use object.convectionCoefficient = 10.0.
object.getConvectionCoefficient = lambda pt: 10.0
```

`ConvectionCoefficient` is an **optional per-particle scalar**, imported and
persisted as `particleConvectionCoefficient`. Its missing-column default is
zero (no convection). A getter `getConvectionCoefficient(pt)` takes priority
over an object attribute/callable `convectionCoefficient`; if neither exists,
PFW writes zero. Values must be nonnegative and finite.

`SurfaceArea` is an **optional PFW-computed positive measure**, imported from a
scalar column into an oriented reference area vector by multiplication with
normalized `SurfaceNormal`. The missing-column default is zero. The PFW
computes an intersection between each **final emitted particle's** box or
simplex and its own tangent plane from `SurfacePosition` / `SurfaceNormal`.
A particle in the surface refinement band whose plane does not intersect its
final geometry receives zero area. In 2D, length is multiplied by
`planeStrainThickness`. In axisymmetry, the segment of the meridional plane
is revolved with the exact linearly varying radius `2*pi*integral(r ds)`.
Cartesian CPTI parents are decomposed before measuring their child areas;
areas are not duplicated across their child tetrahedra/triangles.

**Units must be self-consistent:** `h` is power per (physical area × K), the
area is in the geometry's squared-length units, and `ambientTemperature` is
absolute temperature (K). In SI units, the convective source to particle `p`
is `P_p = h_p * |a_p| * (T_inf - T_p)` watts. This enters the unified particle
internal-energy source ledger, including losses, and contributes to the
explicit thermal stability constraint. The temperature is reevaluated each
thermal substep; no second thermal discretization or grid face condition is
created. Particle temperature and reservoir/source energy are treated
consistently with the existing thermal solver.

## Surface kinematics

The particle stores **both** `particleReferenceSurfaceAreaVector` (immutable
except subdivision) and `particleSurfaceAreaVector` (current). The reference
value is `A0 * n0`. The current value is carried with the **physical**
particle deformation increment (not the occasionally reset constitutive F):

```
a_(n+1) = cof(F_increment) * a_n
```

`|a|` gives current area, and `a/|a|` gives its normal. This uses the same
Nanson transformation as a surface normal but *does not normalize* it. In
axisymmetry the incremental deformation includes hoop stretching. Updating
with the physical increment avoids spurious discontinuity after F-only
constitutive resets. The existing `particleSurfaceNormal` remains untouched
for contact, so its established semantics and optional update rules survive.
The area fields use normal GEOS wrappers, so particle migration, ghosting,
plotting and restart treat them as per-particle state. Runtime subdivision
currently partitions parent oriented area by mass/volume fractions, conserving
the total **area vector**; geometrically exact reclipping after *runtime*
subdivision would require an additional face reconstruction algorithm.

## Cohesive-zone initialization option

Select the new optional input per cohesive region:

```xml
<CohesiveZoneRegion name="interface" tag="1"
                    constitutiveModel="myCZ"
                    useParticleSurfaceAreas="1" />
```

The existing `ReferenceCohesiveZones` event activates the region in the usual
way. At **that** instant, its tagged/cohesive particles project their current
`|particleSurfaceAreaVector|` to each cached CZ node/field using the reference
shape weights, followed by an MPI sum. No extra volume-occupancy normalization
is applied to this physical area. CZ areas remain **per side** of the
interface; adding both sides counts the interface twice. When the option is
`0` (default), the existing mesh/brute-force/axisymmetric nodal CZ area
integration is used unchanged. A region with no nonzero projected areas when
`useParticleSurfaceAreas=1` fails rather than silently falling back to a
potentially inconsistent area.

## Limitations / verification still required

* A particle carries one oriented surface measure. Sharp corners with
  multiple independent exposed faces should be refined into particles with
  distinct surface planes or extended to a per-facet representation. This
  implementation does not automatically detect whether a particle surface
  becomes occluded by contact or exposed by fracture after initialization.
  When a cohesive/contact interface is sealed and no ambient convection is
  desired, assign `h=0` to those particles (or add a separate exposure law).
* Surface areas come from **locally planar** clipping. Curved surfaces converge
  with refinement but are not reconstructed exactly from the underlying CAD.
* Runtime particle splitting uses conservative fractional area allocation,
  not exact clipping. New crack faces created at runtime do not acquire new
  convection area automatically.
* Established temperature/mechanical material support restrictions from the
  staged thermal integration remain; this patch does not add new thermal
  constitutive models or resolve outstanding PGS/CZ merge conflicts.
* Tests run here are standalone Python PFW area tests and the thermal
  numerical C++ unit executable, **not** a GEOS FEM/MPM, MPI or HIP build.
  Rebuild on the target machine and run an insulated/convection cooling test,
  2D/3D/axisymmetric area sums, a deformed interface, a delayed CZ activation,
  and multi-rank interface area consistency checks before production use.
