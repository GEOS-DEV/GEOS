.. _RateAndStateFriction:

Rate-and-state friction
============================

Overview
--------

Two rate-and-state laws are available. ``RateAndStateFrictionAgingLaw`` uses the aging law for the evolution of the
state variable. ``RateAndStateFrictionSlipLaw`` uses the slip law. Both use the same friction coefficient.
They are used by the quasi-dynamic and spring-slider solvers described in :ref:`InducedSeismicity`.

The friction coefficient depends on the slip rate :math:`V` and on the state variable :math:`\theta`:

.. math::

   \mu(V, \theta) = a \, \text{asinh} \left( \frac{V}{2 V_0} \exp \left( \frac{\theta}{a} \right) \right)

where :math:`a` is the direct effect parameter and :math:`V_0` the reference slip rate in m/s.

The aging law reads

.. math::

   \frac{d\theta}{dt} = \frac{b}{D_c} \left( V_0 \exp \left( \frac{\mu_0 - \theta}{b} \right) - V \right)

and the slip law reads

.. math::

   \frac{d\theta}{dt} = - \frac{V}{D_c} \left( \mu(V, \theta) - \mu_0 + (b - a) \ln \frac{V}{V_0} \right)

where :math:`b` is the evolution effect parameter, :math:`D_c` the characteristic slip distance in m and :math:`\mu_0`
the reference friction coefficient.

All five default values are required: ``defaultA``, ``defaultB``, ``defaultDc``, ``defaultReferenceVelocity`` and
``defaultReferenceFrictionCoefficient``. The friction coefficient field starts at :math:`\mu_0`.

The Lagrange multiplier contact solver ``SolidMechanicsLagrangeContact`` does not use the rate-and-state coefficient.
With these laws its limit tangential traction is zero. In ``SolidMechanicsEmbeddedFractures`` a closed element with a
rate-and-state law is always in the slip state.

Example
-------

.. code-block:: xml

  <Constitutive>
    <RateAndStateFrictionSlipLaw
      name="frictionLaw"
      defaultA="0.01"
      defaultB="0.015"
      defaultDc="1.0e-5"
      defaultReferenceVelocity="1.0e-6"
      defaultReferenceFrictionCoefficient="0.6"/>
  </Constitutive>

Parameters
----------

The following attributes are supported by ``RateAndStateFrictionAgingLaw``:

.. include:: /docs/sphinx/datastructure/RateAndStateFrictionAgingLaw.rst

The following attributes are supported by ``RateAndStateFrictionSlipLaw``:

.. include:: /docs/sphinx/datastructure/RateAndStateFrictionSlipLaw.rst
