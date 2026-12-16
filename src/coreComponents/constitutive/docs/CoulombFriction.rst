.. _CoulombFriction:

Coulomb friction
============================

Overview
--------

The ``Coulomb`` law limits the norm of the tangential traction :math:`\mathbf{t}_T` to

.. math::

   \tau_{\lim} = c - \mu \, t_N

where :math:`c` is the cohesion in Pa, :math:`\mu` the friction coefficient and :math:`t_N` the normal traction.
The normal traction is negative in compression, so the limit grows with the compressive load.
A closed element sticks while :math:`\| \mathbf{t}_T \| < \tau_{\lim}` and slips otherwise.
The exact switching rule depends on the solver (see :ref:`FaultModeling`).

``defaultCohesion`` and ``defaultFrictionCoefficient`` are required. They must not be negative, otherwise the input is
rejected. They initialize the element fields ``cohesion`` and ``frictionCoefficient``.

``shearStiffness``, in Pa/m, is read only by ``SolidMechanicsEmbeddedFractures``. In a stick element of that solver the
tangential traction is the shear stiffness times the elastic slip. It has no default value, so it must be given when
this solver is used.

``Coulomb`` is the only friction law supported by ``SolidMechanicsAugmentedLagrangianContact``.

Example
-------

.. code-block:: xml

  <Constitutive>
    <Coulomb
      name="fractureContact"
      defaultCohesion="0.0"
      defaultFrictionCoefficient="0.6"/>
  </Constitutive>

Parameters
----------

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/Coulomb.rst
