.. _FaultModeling:

###########################################
Fault modeling guide
###########################################

This page collects the conventions shared by the contact solvers and gives guidance for choosing a solver and its
parameters. The individual solvers are described in :ref:`SolidMechanicsConformingFractures` and
:ref:`SolidMechanicsEmbeddedFractures`. The contact constitutive models are described in :ref:`ContactModels`.
How to build a fault in the mesh is described in :ref:`FaultMeshes`. Coupling with flow is described in
:ref:`PoromechanicsFractures`.

All contact solvers are quasi-static. A ``timeIntegrationOption`` other than ``QuasiStatic`` is rejected with an input
error. Each contact solver handles at most one fracture region.

Conventions
===========

Local frame
-----------

A conforming fracture element is a pair of matching faces, face 0 and face 1. Its unit normal is

.. math::

   \bar{\mathbf{n}} = \frac{\mathbf{n}_0 - \mathbf{n}_1}{\| \mathbf{n}_0 - \mathbf{n}_1 \|}

where :math:`\mathbf{n}_0` and :math:`\mathbf{n}_1` are the outward normals of the two faces.
A rotation matrix :math:`\mathbf{R}` is built from :math:`\bar{\mathbf{n}}`. Its first column is the normal and its two
other columns are tangent directions. The tangents are computed internally and cannot be set in the input.
All fracture quantities are stored in this local frame, with components ordered as normal, tangent 1, tangent 2.

Displacement jump
-----------------

The displacement jump is the displacement of face 1 minus the displacement of face 0, expressed in the local frame:

.. math::

   \mathbf{g} = \mathbf{R}^T \left( \bar{\mathbf{u}}_1 - \bar{\mathbf{u}}_0 \right)

where :math:`\bar{\mathbf{u}}_i` is the nodal-area-weighted average displacement of face :math:`i`.
A positive normal jump :math:`g_N > 0` means opening. A negative normal jump means interpenetration.
The ``slip`` field is the norm of the two tangential components of the jump.

Traction
--------

The ``traction`` field holds the contact traction in the same local frame. Tension is positive, so a fault under
compression has :math:`t_N < 0`. The fluid pressure in the fracture is not part of this field. In the coupled solvers it
is applied to the faces as a separate term (see :ref:`PoromechanicsFractures`).

The Coulomb limit on the tangential traction is

.. math::

   \tau_{\lim} = c - \mu \, t_N

where :math:`c` is the cohesion and :math:`\mu` the friction coefficient. Because :math:`t_N` is negative in
compression, the limit grows with the compressive load.

Aperture
--------

Three quantities with similar names must be kept apart.

* ``defaultAperture`` is an input of the ``SurfaceElementRegion``. It is required and must be positive. It sets the
  initial aperture used to compute the initial element volume, aperture times area, and it is the default value of
  the ``hydraulicAperture`` field.
* The mechanical aperture, field ``aperture`` in the coupled solvers, is the normal jump :math:`g_N`. It can be zero
  or negative on a closed fault.
* The hydraulic aperture, field ``hydraulicAperture``, is computed from the mechanical aperture, the normal traction
  and the fracture state by a hydraulic aperture model such as :ref:`BartonBandis` or :ref:`HydraulicApertureTable`.
  It sets the fracture volume and, through the permeability model, the fracture transmissibility.

Fracture states
===============

Each fracture element carries an integer field ``fractureState``. Its initial value is ``Stick``.

======== ===== ==============================================================
State    Value Meaning
======== ===== ==============================================================
Stick    0     Closed, no tangential slip during the step
NewSlip  1     Closed and sliding, changed from Stick in the current step
Slip     2     Closed and sliding
Open     3     Opened, zero contact traction
======== ===== ==============================================================

When the solver checks whether the configuration has changed, ``NewSlip`` and ``Slip`` count as the same state.

How each solver uses the states differs.

* ``SolidMechanicsLagrangeContact`` updates the state after each converged Newton loop and solves again until the
  configuration no longer changes (see below).
* ``SolidMechanicsAugmentedLagrangianContact`` updates the state inside the return mapping of the friction law.
* ``SolidMechanicsEmbeddedFractures`` updates the state from the jump with the ``updateFractureState`` function of
  the friction law.
* ``SolidMechanicsLagrangeContactBubbleStab`` never changes the state. It assembles the contact equations on stick
  elements only.

Choosing a solver
=================

``SolidMechanicsLagrangeContact`` (LM)
   Lagrange multipliers on a conforming mesh. The traction is stabilized with the connections of a finite volume
   discretization, named by ``stabilizationName``. It handles stick, slip and opening through an outer loop on the
   configuration. With a rate-and-state friction law the solver uses a zero Coulomb limit, so use a Coulomb law with
   this solver.

``SolidMechanicsAugmentedLagrangianContact`` (ALM)
   Augmented Lagrangian on a conforming mesh, with face bubble functions for stability. The multiplier is updated
   either at every Newton iteration or after Newton converges. The contact kernels support the ``Coulomb`` friction law
   only. The cells next to the fault must use ``ElasticIsotropic`` or a model derived from it. On tetrahedral meshes
   ``useHighOrderQuadratureRule="1"`` is required. This solver can initialize the fault traction from the stress
   in the adjacent cells (see :ref:`PoromechanicsFractures`).

``SolidMechanicsLagrangeContactBubbleStab``
   Lagrange multipliers with face bubble stabilization. The fault stays in the stick state. The normal jump and the
   tangential jump increment are constrained to a target, which is zero unless an induced seismicity solver prescribes
   a slip increment (see :ref:`InducedSeismicity`). On tetrahedral meshes ``useHighOrderQuadratureRule="1"`` is
   required.

``SolidMechanicsEmbeddedFractures`` (EFEM)
   Embedded fractures that cut the cells of a non-conforming mesh. Contact is enforced with a penalty,
   ``contactPenaltyStiffness``. The shear stiffness in stick comes from the ``shearStiffness`` of the ``Coulomb`` law.

In short, use LM or ALM for a fault that may slip or open on a conforming mesh. Use ALM when the traction should be
initialized from the in-situ stress. Use EFEM when the fault cannot be meshed. Use BubbleStab inside a
``QuasiDynamicEQ`` simulation.

Parameter guidance
==================

LM
--

* ``stabilizationName`` is required. It names a finite volume discretization, for example a TPFA, defined in
  ``NumericalMethods``. ``stabilizationScalingCoefficient`` scales the stabilization. Its default is 1.0.
* The solver computes its tolerances per element from the stiffness of the adjacent cells. The normal displacement
  tolerance is the normal term of the inverse stiffness of the adjacent cells, times the face area, times their mean
  Young's modulus, divided by :math:`2 \times 10^7`. The sliding tolerance uses the tangential terms in the same way. The normal traction tolerance
  is half the mean modulus divided by the characteristic length, times the normal displacement tolerance.
  These tolerances are not input parameters.
* An element changes state as follows after each converged Newton loop.

  - An open element becomes ``Stick`` when :math:`g_N \le -` the normal displacement tolerance. Otherwise it stays open.
  - A closed element opens when :math:`t_N >` the normal traction tolerance.
  - Otherwise, a stick element slips when :math:`|\mathbf{t}_T| > \tau_{\lim} / 0.95`. It becomes ``NewSlip``.
  - A sliding element sticks when :math:`|\mathbf{t}_T| \le \tau_{\lim} / 1.05`. Otherwise it stays in ``Slip``.
  - The 5 % band is hard-coded. It keeps elements from switching back and forth near the limit.

* ``configurationTolerance`` is the fraction of the fault area allowed to change state for the configuration to be
  accepted. Its default is 0.0, so the configuration must stop changing. ``maxNumConfigurationAttempts`` limits the
  number of outer loops. Its default is 10.
* ``useLocalYieldAcceleration`` (default 0) enables a local acceleration of the shear yield check of stick elements,
  to reduce the number of configuration loops. ``localYieldAccelerationBuffer`` (default 0.1) limits it to stick
  elements whose traction is close to the limit.

ALM
---

* ``simultaneous`` (default 1) updates the multiplier at every Newton iteration. With 0 the multiplier is updated after
  Newton converges.
* ``symmetric`` (default 1) drops the dependence of the sliding traction on the normal jump in the Jacobian, so the
  contact part of the Jacobian is symmetric.
* The penalty coefficients are ``iterativePenaltyNFac`` (default 10) and ``iterativePenaltyTFac`` (default 0.1).
  Each penalty, in Pa/m, is the factor times the mean modulus of the adjacent cells divided by their characteristic
  length.
* ``tolJumpDispNFac`` (default 1e-7) and ``tolJumpDispTFac`` (default 1e-5) set the normal and tangential jump
  tolerances. ``tolNormalTracFac`` (default 0.5) sets the normal traction tolerance. ``tolTauLimit`` (default 0.05)
  is the relative tolerance on the Coulomb limit.
* ``isAnisotropic`` (default 1) computes the characteristic length from the bounding box of the cell. With 0 it is
  computed from the cell volume.
* With ``logLevel="1"`` or more, the solver prints an ``ALM convergence summary`` with one code per element.
  Code 0 means converged. Code 1 means stick with an opening jump. Code 2 means interpenetration. Code 3 means stick
  with a slip increment above tolerance. Code 4 means a tangential traction above
  :math:`\tau_{\lim} (1 + \text{tolTauLimit})`.

EFEM
----

* ``contactPenaltyStiffness`` is required, in Pa/m. A closed element has :math:`t_N = k_{pen} \, g_N`.
* ``shearStiffness`` of the ``Coulomb`` law, in Pa/m, is needed for the stick shear traction.
* The ``displacementJumpThreshold`` of the friction law sets the opening threshold. Its default is the machine epsilon.
* ``useStaticCondensation`` defaults to 0.

Contact law
-----------

``defaultCohesion`` and ``defaultFrictionCoefficient`` of the ``Coulomb`` law are required and must not be negative.
``shearStiffness`` has no default and is read by EFEM only.

Linear solver and MGR
=====================

With ``preconditionerType="mgr"`` each solver selects its own MGR strategy. See :ref:`MGR` for the strategies.

================================================ =========================================================
Solver                                           MGR strategy
================================================ =========================================================
``SolidMechanicsLagrangeContact``                ``lagrangianContactMechanics``
``SolidMechanicsLagrangeContactBubbleStab``      ``lagrangianContactMechanicsBubbleStab``
``SolidMechanicsAugmentedLagrangianContact``     ``augmentedLagrangianContactMechanics``
``SolidMechanicsEmbeddedFractures``              ``solidMechanicsEmbeddedFractures``
================================================ =========================================================

``SolidMechanicsLagrangeContact`` also accepts ``preconditionerType="block"``.
``SolidMechanicsAugmentedLagrangianContact`` sets ``isSymmetric`` and separate displacement components for AMG.
With ``useStaticCondensation="1"``, ``SolidMechanicsEmbeddedFractures`` uses AMG with separate components.
The strategies of the coupled poromechanics solvers are listed in :ref:`PoromechanicsFractures`.
