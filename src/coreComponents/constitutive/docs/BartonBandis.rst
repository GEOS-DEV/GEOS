.. _BartonBandis:

Barton-Bandis hydraulic aperture
=================================

The ``BartonBandis`` model gives the hydraulic aperture :math:`a_h` of a fracture element from its normal displacement
jump :math:`g_N`, its normal traction :math:`t_N` and its state:

.. math::

   a_h =
   \begin{cases}
   g_N + a_0 & \text{if the element is open} \\
   \dfrac{a_0}{1 - 9 \, t_N / \sigma_{ref}} & \text{otherwise}
   \end{cases}

where :math:`a_0` is ``referenceAperture`` in m and :math:`\sigma_{ref}` is ``referenceNormalStress`` in Pa.
The normal traction is negative in compression, so the hydraulic aperture of a closed element decreases from
:math:`a_0` as the compression grows.

``referenceNormalStress`` is required and must be positive. ``referenceAperture`` defaults to 1e-6 m.

Example
-------

.. code-block:: xml

  <Constitutive>
    <BartonBandis
      name="hApertureModel"
      referenceNormalStress="1.0e6"
      referenceAperture="1.0e-4"/>
  </Constitutive>

Parameters
----------

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/BartonBandis.rst
