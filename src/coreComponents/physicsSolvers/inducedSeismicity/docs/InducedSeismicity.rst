.. _InducedSeismicity:

#####################################
Induced seismicity solvers
#####################################

Introduction
============

Two families of solvers model induced seismicity. The quasi-dynamic solvers evolve slip on a fault with a
rate-and-state friction law. The ``SeismicityRate`` solver computes a seismicity rate in the cells from the stress
history, without modeling slip.

The rate-and-state friction laws are described in :ref:`RateAndStateFriction`. The fault conventions are described in
:ref:`FaultModeling`.

Quasi-dynamic rate-and-state solvers
====================================

Solvers
-------

=============================== ================================== ==================================================
Solver                          Time integration                   Shear traction
=============================== ================================== ==================================================
``ImplicitSpringSlider``        backward Euler, Newton             spring-slider
``ExplicitSpringSlider``        embedded Runge-Kutta               spring-slider
``ImplicitQuasiDynamicEQ``      backward Euler, Newton             stress solver named by ``stressSolverName``
``ExplicitQuasiDynamicEQ``      embedded Runge-Kutta               stress solver named by ``stressSolverName``
=============================== ================================== ==================================================

All four solvers act on a ``SurfaceElementRegion`` whose ``materialList`` contains a ``RateAndStateFrictionAgingLaw`` or
a ``RateAndStateFrictionSlipLaw``.

Governing equations
-------------------

On each fault element the slip rate :math:`V` and the state variable :math:`\theta` satisfy the quasi-dynamic force
balance

.. math::

   \| \boldsymbol{\tau} \| - \eta V - \sigma_n \, \mu(V, \theta) = 0

together with the state evolution law of the friction model. Here :math:`\boldsymbol{\tau}` is the shear traction,
:math:`\sigma_n` the normal traction counted positive in compression and :math:`\eta` the ``shearImpedance``, in Pa·s/m.
``shearImpedance`` is required. The slip velocity is aligned with the shear traction.

Fields and initial conditions
-----------------------------

The solvers use the fault fields ``slipRate``, ``slipVelocity``, ``stateVariable``, ``normalTraction``,
``shearTraction``, ``backgroundNormalStress`` and ``backgroundShearStress``.
The initial conditions are set with ``FieldSpecification`` blocks and applied at cycle 0.

* Give either ``slipRate`` or the two components of ``slipVelocity``, not both. Giving both stops the run with an
  error. A negative ``slipRate`` also stops the run.
* When ``slipRate`` is given, the slip velocity is computed from the force balance and the background stresses.
  When ``slipVelocity`` is given, ``slipRate`` is set to its norm.
* ``normalTraction`` and ``shearTraction`` start from ``backgroundNormalStress`` and ``backgroundShearStress``.
  The background normal stress is positive in compression.

Implicit solvers
----------------

At each step the implicit solvers first update the shear traction with the slip increment of the previous step. They
then solve the force balance and the state law with Newton's method and a backward Euler step. The slip rate is kept
between 0 and :math:`\| \boldsymbol{\tau} \| / \eta`. ``newtonTol`` and ``newtonMaxIter`` of the
``NonlinearSolverParameters`` control the Newton loop.

If Newton fails, the step is halved, up to five attempts. The step is covered in up to five substeps.
The slip increment is the slip velocity times the time step. The next time step is ``targetSlipIncrement`` divided by
the maximum slip rate on the fault. ``targetSlipIncrement`` defaults to 1e-7 m.

Explicit solvers
----------------

The explicit solvers integrate the slip and the state variable with the Bogacki-Shampine 3(2) embedded Runge-Kutta
method. The shear traction is updated at each stage. A PID controller adapts the time step from the error estimate.
Its gains are 0.6, -0.2 and 0, with relative and absolute tolerances of 1e-6 and a safety factor of 0.81.
These values are fixed in the code and cannot be set from the input.

Spring-slider
-------------

The spring-slider solvers compute the shear traction of each element from a spring loaded at a constant rate:

.. math::

   \tau_i = \tau_{i,n} + \dot{\tau} \, \Delta t - k \, \Delta s_i

for each tangential component :math:`i`, where :math:`\Delta s_i` is the slip increment.
The loading rate is :math:`\dot{\tau} = 10^{-4}` Pa/s. The spring stiffness is
:math:`k = 0.9 \, \sigma_n (b - a) / D_c`, 90 % of the critical stiffness. Both values are fixed in the code.

Quasi-dynamic earthquake solvers
--------------------------------

``ImplicitQuasiDynamicEQ`` and ``ExplicitQuasiDynamicEQ`` compute the tractions with a contact solver named by
``stressSolverName``. At each stress update:

#. The slip increment is passed to the contact solver as a target tangential jump, with a zero normal jump.
#. The contact solver runs one step. The example decks use ``SolidMechanicsLagrangeContactBubbleStab``, which
   enforces the target jump. It is used alone or inside a ``OneWayCoupledFractureFlowContactMechanics`` solver
   (see :ref:`PoromechanicsFractures`).
#. The fault tractions are the background stresses plus the contact traction:
   :math:`\sigma_n = \sigma_{n,bg} - t_N` and :math:`\tau_i = \tau_{i,bg} + t_{T,i}`. The minus sign converts the
   contact traction, negative in compression, to a normal stress positive in compression.

Seismicity rate
===============

The ``SeismicityRate`` solver works on cell regions. It projects the stress of each cell on a fault orientation given
by ``faultNormalDirection`` and ``faultShearDirection``. The two vectors are normalized and must be orthogonal,
otherwise the run stops with an error. The stress is the average over the quadrature points of the cell. When the
region holds a fluid, the total stress is the solid stress minus the Biot coefficient times the pressure on the
diagonal.

The projected tractions are stored in ``projectedNormalTraction`` and ``projectedShearTraction``. When
``stressSolverName`` is given, the stress solver is run before each step and once at cycle 0 to set the initial
tractions. Without a stress solver the projected tractions are set with ``FieldSpecification`` blocks.

The effective normal stress, positive in compression, is :math:`\bar{\sigma} = -\sigma_n` without fluid and
:math:`\bar{\sigma} = -\sigma_n - p` with fluid. The seismicity rate follows the closed-form solution of Dieterich.
With

.. math::

   g(t) = \frac{| \tau(t) | + \dot{\tau}_{bg} \, t}{a \, \bar{\sigma}(t)} - \frac{| \tau_0 |}{a \, \bar{\sigma}_0}

the rate relative to the background rate is

.. math::

   R = \frac{e^{g}}{D}, \qquad D_{n+1} = D_n + \frac{\Delta t}{2 t_a} \left( e^{g_{n+1}} + e^{g_n} \right),
   \qquad t_a = \frac{a \, \bar{\sigma}_0}{\dot{\tau}_{bg}}

where :math:`a` is ``directEffect``, :math:`\dot{\tau}_{bg}` is ``backgroundStressingRate`` in Pa/s, :math:`t` is the
simulation time and the subscript 0 denotes the initial state. The solver stores :math:`\ln D` in ``logDenom`` to avoid
overflow and writes :math:`R` in the field ``seismicityRate``. ``directEffect`` and ``backgroundStressingRate`` are
required.

Parameters
==========

The following attributes are supported by ``ImplicitQuasiDynamicEQ``:

.. include:: /docs/sphinx/datastructure/ImplicitQuasiDynamicEQ.rst

The following attributes are supported by ``ExplicitQuasiDynamicEQ``:

.. include:: /docs/sphinx/datastructure/ExplicitQuasiDynamicEQ.rst

The following attributes are supported by ``ImplicitSpringSlider``:

.. include:: /docs/sphinx/datastructure/ImplicitSpringSlider.rst

The following attributes are supported by ``ExplicitSpringSlider``:

.. include:: /docs/sphinx/datastructure/ExplicitSpringSlider.rst

The following attributes are supported by ``SeismicityRate``:

.. include:: /docs/sphinx/datastructure/SeismicityRate.rst
