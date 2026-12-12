.. _ParallelPlatesPermeability:


####################################################
Parallel Plates Permeability Model
####################################################


Overview
======================

The parallel plates permeability model defines the relationship between the hydraulic
fracture aperture and its corresponding permeability following the classic lubrication model (`Witherspoon et al.`_ ) .
In this model, the two fracture walls are assumed to be smooth and parallel to each other and separated by a uniform aperture.

.. math::
   k =  \frac{a^3}{12}

where :math:`a` denotes the hydraulic fracture aperture.

Remark: :math:`k`, dimensionally, is not a permeability (as it is expressed in :math:`m^3`).


Joint roughness coefficient
----------------------------

Optionally, the effect of the roughness of the fracture walls can be accounted for through the
joint roughness coefficient (JRC), following the empirical relation of `Barton et al. (1985)`_.
Barton's relation reduces the aperture :math:`E` provided to the model to

.. math::
   e_h = \frac{E^2}{\text{JRC}^{2.5}}

where both apertures are expressed in microns (:math:`\mu m`).
This relation is only meaningful where :math:`e_h \le E`, i.e. where :math:`E \le \text{JRC}^{2.5}`.
To avoid a kink in the permeability (and in its derivatives) at the switch point :math:`E = \text{JRC}^{2.5}`,
GEOS uses a power-mean regularization between :math:`E^2 / \text{JRC}^{2.5}` and :math:`E`:

.. math::
   e_h = E \left( 1 + \left( \frac{\text{JRC}^{2.5}}{E} \right)^{p} \right)^{-1/p}

where :math:`p \ge 1` is the regularization factor.
The reduced aperture tends to :math:`E^2 / \text{JRC}^{2.5}` for :math:`E \ll \text{JRC}^{2.5}`
and to :math:`E` for :math:`E \gg \text{JRC}^{2.5}`, and always satisfies :math:`e_h \le E`.
Larger values of :math:`p` give a sharper transition, recovering :math:`\min( E, E^2 / \text{JRC}^{2.5} )` as :math:`p \to \infty`.

- The JRC must be between 1 and 20 (from smooth to very rough walls); non-negative values outside this range raise an input error.
- The correction is enabled by setting the ``jointRoughnessCoefficient`` attribute.
  If it is not specified or negative (default: -1), the correction is disabled.
- The regularization factor :math:`p` is set with the ``regularizationFactor`` attribute (default: 8).
  It must be greater than or equal to 1.

For example, with :math:`p = 8` and :math:`E = 100 \mu m`, :math:`\text{JRC} = 10` gives
:math:`e_h \approx 31.6 \mu m` (close to Barton's :math:`100^2 / 10^{2.5}`), while :math:`\text{JRC} = 5`
gives :math:`e_h \approx 99.88 \mu m`, slightly below :math:`E` (Barton's relation alone would give
:math:`179 \mu m > E`).



Parameters
======================

The Parallel Plates Permeability Model can be called in the
``<Constitutive>`` block of the input XML file.
This permeability model must be assigned a unique name via the
``name`` attribute.
This name is used to assign the model to regions of the physical
domain via a ``materialList`` attribute in the ``<ElementRegions>``
block.

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/ParallelPlatesPermeability.rst


.. _Witherspoon et al.: https://agupubs.onlinelibrary.wiley.com/doi/pdf/10.1029/WR016i006p01016

.. _Barton et al. (1985): https://doi.org/10.1016/0148-9062(85)93227-9
