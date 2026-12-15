.. _WellIndex:

#######################################
Well Index
#######################################

Introduction
=============

The well index, also called the well transmissibility or connection factor, links the pressure in a well segment to the pressure of the reservoir element that the segment perforates.
In the perforation terms of the :ref:`CompositionalMultiphaseWell`, the rate of phase :math:`\ell` through a perforation is

.. math::
  q_{\ell} = WI \, \lambda_{\ell} \, \Delta \Phi ,

where :math:`\lambda_{\ell}` is the phase mobility and :math:`\Delta \Phi` is the potential difference between the well segment and the reservoir element.
The well index :math:`WI` carries the geometry only.
It has the units of a permeability times a length, square metres times metres.

A reservoir element is much larger than the wellbore, so the pressure of the element is not the pressure near the well.
Peaceman showed that the element pressure equals the steady radial pressure at an equivalent radius :math:`r_{eq}` from the well [1]_ [2]_.
The well index follows from the radial flow solution between the wellbore radius :math:`r_w` and :math:`r_{eq}`.

GEOS computes the well index for each perforation at the first time step from the element geometry, the element permeability, the well radius and the well direction.
The user can also give it directly in the XML input, as explained at the end of this page.

Peaceman well index for a well along an axis
=============================================

Consider a well along the axis :math:`z` of a box-shaped element of sizes :math:`\Delta x`, :math:`\Delta y` and :math:`\Delta z`, with diagonal permeability :math:`k_x`, :math:`k_y`, :math:`k_z`.
Peaceman's equivalent radius for a non-square element with anisotropic permeability [2]_ is

.. math::
  r_{eq} = 0.28 \, \frac{ \left( \Delta x^2 \sqrt{k_y / k_x} + \Delta y^2 \sqrt{k_x / k_y} \right)^{1/2} }{ \left( k_y / k_x \right)^{1/4} + \left( k_x / k_y \right)^{1/4} } .

The well index over a well length :math:`h` is

.. math::
  WI = \frac{ 2 \pi \, h \, \sqrt{k_x k_y} }{ \ln \left( r_{eq} / r_w \right) + s } ,

where :math:`s` is the skin factor of the perforation.
For a well along an axis that crosses the whole element, :math:`h = \Delta z`.
A well along :math:`x` or :math:`y` uses the same formulas with the axes permuted.
In general, the well index along axis :math:`i` uses the two transverse sizes :math:`d_1, d_2`, the two transverse permeabilities :math:`k_1, k_2` and a length :math:`h_i` along :math:`i`.
We write it :math:`WI_i = WI(d_1, d_2, k_1, k_2, h_i)`.

GEOS computes the element sizes from the bounding box of the element nodes.
The size :math:`\Delta z` is then set to :math:`V / (\Delta x \, \Delta y)`, where :math:`V` is the element volume, so that the three sizes give the right volume.

Well index of a deviated well: projection method
=================================================

A deviated well crosses the element along a slanted line.
Its length in the element and its direction both matter.
GEOS uses the projection method studied by Shu [3]_: the well segment inside the element is projected onto the three axes, a Peaceman index is computed for each projection, and the three indices are combined in quadrature.

Chord of the well in the element
---------------------------------

Let :math:`\mathbf{p}` be the perforation location and :math:`\mathbf{u}` the unit direction of the well segment that holds the perforation.
The well line is :math:`\mathbf{x}(t) = \mathbf{p} + t \, \mathbf{u}`.
Each face :math:`f` of the element has a center :math:`\mathbf{c}_f` and a unit normal :math:`\mathbf{n}_f`, oriented outward from the element center.
The line meets the plane of face :math:`f` at

.. math::
  t_f = \frac{ \mathbf{n}_f \cdot \left( \mathbf{c}_f - \mathbf{p} \right) }{ \mathbf{n}_f \cdot \mathbf{u} } .

The line leaves the element through the faces with :math:`\mathbf{n}_f \cdot \mathbf{u} > 0` and enters it through the faces with :math:`\mathbf{n}_f \cdot \mathbf{u} < 0`.
Faces parallel to the line are skipped.
For a convex element, the part of the line inside the element is the interval between

.. math::
  t_{min} = \max_{ \mathbf{n}_f \cdot \mathbf{u} < 0 } t_f
  \quad \text{and} \quad
  t_{max} = \min_{ \mathbf{n}_f \cdot \mathbf{u} > 0 } t_f ,

and the chord length is :math:`L = t_{max} - t_{min}`.
This construction holds for hexahedra, including distorted ones whose faces are close to planar, and for tetrahedra, wedges and pyramids.

Projection and combination
---------------------------

The chord projects onto the axes with lengths

.. math::
  h_x = L \, |u_x| , \quad h_y = L \, |u_y| , \quad h_z = L \, |u_z| .

Each projection gets the Peaceman index of a well along that axis:

.. math::
  WI_x = WI(\Delta y, \Delta z, k_y, k_z, h_x) , \quad
  WI_y = WI(\Delta x, \Delta z, k_x, k_z, h_y) , \quad
  WI_z = WI(\Delta x, \Delta y, k_x, k_y, h_z) .

A projection shorter than :math:`10^{-6} L` is dropped.
The well index of the perforation is

.. math::
  WI = \sqrt{ WI_x^2 + WI_y^2 + WI_z^2 } .

The skin factor enters each directional index through its denominator.

Limit of a well along an axis
------------------------------

For a well along :math:`z` in a box-shaped element, :math:`\mathbf{u} = (0, 0, \pm 1)`, the chord is :math:`L = \Delta z`, and only :math:`h_z = \Delta z` is nonzero.
The projection method then gives :math:`WI = WI_z`, the classic Peaceman index of the previous section.
Wells along :math:`x` or :math:`y` behave the same way.
For a horizontal well at 45 degrees in the :math:`x`-:math:`y` plane of a square element with :math:`k_x = k_y`, the two projections are equal and the index is :math:`\sqrt{2}` times the index of one projection.

Fallback
---------

If the reservoir element is not a cell element, for instance a surface element of a fracture, or if no chord is found, GEOS falls back to the axis method.
It snaps the well to the axis with the largest component of :math:`\mathbf{u}` and uses the Peaceman index along that axis with :math:`h` equal to the element size along it.

Limits of the method
=====================

The method has three known limits.

- The transverse sizes :math:`d_1, d_2` come from the bounding box of the element.
  For a strongly distorted element, the bounding box overestimates them and the equivalent radius.
- The chord is the length of the whole well line inside the element.
  When several perforations fall in the same element, each of them gets the full chord, so the element is counted more than once.
- The Peaceman formulas assume steady radial flow far from the ends of the well.
  End effects near the toe and the heel, and the interaction between neighbouring wells, are not modelled.

Aavatsmark and Klausen derived well indices for wells that are not aligned with the grid from the analytical flow field around a slanted well [4]_.
Their approach handles end effects and full permeability tensors, and is a possible extension.

Giving the well index in the input
===================================

Each ``Perforation`` element of a well accepts two optional attributes.

- ``transmissibility`` sets the well index :math:`WI` of that perforation directly, in square metres times metres.
  When it is given, GEOS uses it as is and skips the computation above.
  A value of zero closes the perforation.
- ``skinFactor`` sets the dimensionless skin factor :math:`s` used in the computed index.
  Its default value is zero.

For example:

.. code-block:: xml

  <Perforation
    name="perf1"
    distanceFromHead="12.5"
    transmissibility="1.5e-12"/>

References
===========

.. [1] D. W. Peaceman, "Interpretation of well-block pressures in numerical reservoir simulation",
   SPE Journal 18(3), 183-194, 1978.

.. [2] D. W. Peaceman, "Interpretation of well-block pressures in numerical reservoir simulation with nonsquare grid blocks and anisotropic permeability",
   SPE Journal 23(3), 531-543, 1983.

.. [3] J. Shu, "Comparison of various techniques for computing well index",
   MS thesis, Stanford University, 2005.

.. [4] I. Aavatsmark and R. A. Klausen, "Well index in reservoir simulation for slanted and slightly curved wells in 3D grids",
   SPE Journal 8(1), 41-48, 2003.
