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
It has the units of a permeability times a length, square meters times meters.

A reservoir element is much larger than the wellbore, so the pressure of the element is not the pressure near the well.
Peaceman showed that the element pressure equals the steady radial pressure at an equivalent radius :math:`r_{eq}` from the well [1]_ [2]_.
The well index follows from the radial flow solution between the wellbore radius :math:`r_w` and :math:`r_{eq}`.

GEOS computes the well index of each perforation once, during the setup of the first time step, after the permeability has been initialized.
It uses the element geometry, the element permeability, the well radius and the well direction.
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

For a hexahedron, GEOS takes the element sizes from the centers of its six faces.
Each face is paired with the face opposite to it, the size of a pair is the distance between the two face centers, and each pair goes to the axis it lines up with best.
For a box-shaped element these are its edge lengths.
For an element in a dipping layer or in a grid rotated about the vertical, they are the sizes of the element in its own frame: a 20 m by 20 m element turned 45 degrees keeps sizes of 20 m.
For other elements, GEOS takes the sizes from the bounding box of the element nodes.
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

When several perforations of a well fall in the same element, they share its chord.
Each perforation takes the part of the well line inside the element that is closer to it than to the next perforations on either side, and its index is scaled by that fraction of the chord.
Perforations 0.5 m and 1.5 m below the top of a 2 m element each get half of the index of the element, so the element is counted once.
Without a chord, the perforations share the index equally.

Limits of the method
=====================

The method has two known limits.

- On tetrahedra, wedges and pyramids, the transverse sizes :math:`d_1, d_2` come from the bounding box of the element, which overestimates them and the equivalent radius.
  On hexahedra they come from the face centers, which assumes that opposite faces are roughly parallel.
- The Peaceman formulas assume steady radial flow far from the ends of the well.
  End effects near the toe and the heel, and the interaction between neighboring wells, are not modeled.

The first limit matters most on unstructured meshes.
On tetrahedra, wedges and pyramids the chord is exact, but the transverse sizes, and with them the equivalent radius, are approximate.
The well index on these elements is therefore an approximation, better than the axis method for deviated wells but not as accurate as on box-shaped elements.

Two extensions address these limits.
Aavatsmark and Klausen derived a seminumerical well index for wells in any direction that also takes the neighboring elements into account, for a homogeneous medium with diagonal permeability [4]_.
Their method applies to any grid.
Wolfsteiner, Durlofsky and Aziz computed well indices on arbitrary grids from a semianalytical reference solution built on Green's functions, which also covers curved and multilateral wells and end effects [5]_.
Both compute the index from a local numerical solution around the well, which is the planned extension for unstructured meshes.

Verification
=============

The projection method was compared with the exact pressure of a straight well with a uniform rate along its length, in a homogeneous slab 100 m thick with closed top and bottom.
The reservoir is discretized with box-shaped elements of 20 m by 20 m by 2 m and a two-point flux approximation, with the exact pressure imposed on the outer elements.
For each element crossed by the well, the reference well index is the one that makes the computed well pressure equal to the exact one.
The table gives the median error over the elements away from the top and bottom, for wells at several angles from the vertical.

.. list-table:: Median error of the well index per element
   :header-rows: 1

   * - Angle from the vertical
     - Axis method, isotropic
     - Projection, isotropic
     - Axis method, :math:`k_z = k_x / 10`
     - Projection, :math:`k_z = k_x / 10`
   * - 0 degrees
     - 0.1 %
     - 0.1 %
     - 0.1 %
     - 0.1 %
   * - 30 degrees
     - 12.7 %
     - 5.0 %
     - 3.7 %
     - 1.2 %
   * - 45 degrees
     - 27.6 %
     - 7.8 %
     - 6.6 %
     - 2.0 %
   * - 60 degrees
     - 457 %
     - 8.8 %
     - 273 %
     - 6.6 %
   * - 75 degrees
     - 183 %
     - 5.8 %
     - 158 %
     - 10.6 %

The axis method underestimates the index up to 45 degrees, where it treats the well as vertical with the element height as its length, and overestimates it beyond, where it uses the full horizontal element size for a well that runs only a few meters inside the element.
The projection method stays within 11 % at every angle.
The unit test ``testWellIndexProjection`` checks the implementation against the formulas of this page for vertical, horizontal, deviated, anisotropic, off-center, dipping and tetrahedral cases.
The unit test ``testWellChord`` checks the chord on single wedge, pyramid, tetrahedral and hexahedral cells against exact lengths, including a well parallel to a face, reversed face orientations and cells in field coordinates.

Example
========

The integrated test ``dead_oil_deviated_wells_3d.xml`` holds a deviated injector, 60 degrees from the vertical on an azimuth of 30 degrees, and a horizontal producer on the same azimuth.
The injector needs no input beyond its trajectory and its perforations: GEOS computes the projection index of each perforation.

.. literalinclude:: ../../../../../../inputFiles/compositionalMultiphaseWell/dead_oil_deviated_wells_3d.xml
  :language: xml
  :start-after: <!-- SPHINX_WELL_INDEX_DEVIATED -->
  :end-before: <!-- SPHINX_WELL_INDEX_DEVIATED_END -->

Giving the well index in the input
===================================

Each ``Perforation`` element of a well accepts two optional attributes.

- ``transmissibility`` sets the well index :math:`WI` of that perforation directly, in square meters times meters.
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

.. [5] C. Wolfsteiner, L. J. Durlofsky and K. Aziz, "Calculation of well index for nonconventional wells on arbitrary grids",
   Computational Geosciences 7, 61-82, 2003.
