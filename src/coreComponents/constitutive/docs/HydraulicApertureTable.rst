.. _HydraulicApertureTable:

Hydraulic aperture table
============================

Overview
--------

The ``HydraulicApertureTable`` model reads the hydraulic aperture :math:`a_h` from a one-dimensional
``TableFunction`` of the normal displacement jump :math:`g_N`. The table is named by ``apertureTableName``.
It does not depend on the normal traction or on the fracture state.

The table must satisfy three conditions, otherwise the input is rejected.

* Its last coordinate is 0. The table therefore covers the closed range :math:`g_N \le 0`.
* It has at least two points.
* The slope :math:`s` of its last segment is below 1.

At initialization the table is extended for :math:`g_N > 0`. The last segment is continued up to the transition
aperture

.. math::

   a_t = \frac{h_n}{1 - s}

where :math:`h_n` is the last table value, at :math:`g_N = 0`. Beyond :math:`a_t` the hydraulic aperture equals the
normal jump. The original and modified tables are printed in the log.

With ``clampNegativeNormalJump="1"`` the table is evaluated at :math:`\max(g_N, 0)`. A closed element then keeps the
hydraulic aperture of the table at zero jump, with a zero derivative. The default is 0.

``apertureTolerance`` is registered but not used by the current implementation. ``referenceAperture`` is not used
by this model either.

Example
-------

.. code-block:: xml

  <Constitutive>
    <HydraulicApertureTable
      name="hApertureModel"
      apertureTableName="apertureTable"/>
  </Constitutive>

  <Functions>
    <TableFunction
      name="apertureTable"
      coordinates="{ -1.0e-3, 0.0 }"
      values="{ 1.0e-6, 1.0e-3 }"/>
  </Functions>

Parameters
----------

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/HydraulicApertureTable.rst
