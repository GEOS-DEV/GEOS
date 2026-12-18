# Spycher–Pruess conservation regressions

These four small closed-domain tests exercise the CO2/brine fluid in mass and
molar formulations, with and without heat transport. Each uses ten cells,
1 mol NaCl/kg H2O, fixed porosity 0.2, cell volume 0.1 m3, and unequal initial
pressure and composition in the two halves. Thermal cases also start at 380 K
and 430 K. There are no external mass or heat sources. Both phases are present.

`spycherPruessConservation.ats` registers one-rank GEOS runs followed by
`check_conservation.py`. The normal recursive `inputFiles/main.ats` discovers
them. The checks need Python and NumPy; they do not use saved solution baselines
or ThermoPack. They verify:

- Component inventories reconstructed from saturation, phase density and phase
  composition at every output time.
- Agreement with the primary component-density fields and conservation of those
  fields separately.
- Phase-composition normalization, saturation closure and finite physical values.
- Total fluid-plus-solid internal energy in the thermal cases.
- A complete timeline and significant evolution from the nonuniform initial state.

Conservation and closure tolerances are 1e-7, with denominators floored at one
in the corresponding units. Pressure must change by more than 1e4 Pa. The
checker intentionally requires these serial, ten-cell ASCII-VTK fixtures.
Changing mesh geometry or porosity requires updating its inventory weights.

For a standalone thermal mass-basis run:

```sh
geosx -i /path/to/thermal_mass.xml -o /path/to/output
python check_conservation.py --output /path/to/output --thermal --mass
```

Omit `--thermal` for isothermal output and `--mass` for molar output. Running
the same physical initial state on both bases additionally permits a trajectory
comparison; the external validation study checks pressure, temperature,
saturation and component mass density between each pair.

These tests expose the volatile-water conversion defect even when primary
inventories alone appear conserved. They establish numerical consistency and
conservation, not independent physical accuracy of saline correlations or
steam/geothermal applicability. GPU and multi-rank coverage are separate work.
