.. _ContactModels:

Contact models
============================

Contact models describe the behavior of a fracture or fault element. They are listed in the ``materialList`` of the
``SurfaceElementRegion`` that holds the fracture. Two kinds of models exist.

* A friction law gives the limit tangential traction and, for some solvers, the traction itself.
  The contact solvers find it in the fracture region by its type. See :ref:`FaultModeling` for the conventions on
  traction and displacement jump.
* A hydraulic aperture model gives the hydraulic aperture from the normal displacement jump, the normal traction and
  the fracture state. It is used by the coupled poromechanics solvers with conforming fractures
  (see :ref:`PoromechanicsFractures`).

.. toctree::
   :maxdepth: 1

   CoulombFriction

   FrictionlessContact

   RateAndStateFriction

   BartonBandis

   HydraulicApertureTable
