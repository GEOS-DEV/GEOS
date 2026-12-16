.. _PoromechanicsFractures:

#####################################
Poromechanics with fractures
#####################################

Introduction
============

These solvers couple a flow solver with a contact solver. The fracture or fault is a ``SurfaceElementRegion`` in which
the fluid flows and on whose faces the contact traction acts. The conventions for the local frame, the displacement
jump and the traction are given in :ref:`FaultModeling`. The building of the fault in the mesh is described in
:ref:`FaultMeshes`.

Solvers
=======

========================================================================= =============================================== ==========================
Solver                                                                    Contact solver                                  Flow solver
========================================================================= =============================================== ==========================
``SinglePhasePoromechanicsConformingFractures``                           ``SolidMechanicsLagrangeContact``               single-phase
``SinglePhaseReservoirPoromechanicsConformingFractures``                  ``SolidMechanicsLagrangeContact``               single-phase with wells
``SinglePhasePoromechanicsConformingFracturesALM``                        ``SolidMechanicsAugmentedLagrangianContact``    single-phase
``SinglePhaseReservoirPoromechanicsConformingFracturesALM``               ``SolidMechanicsAugmentedLagrangianContact``    single-phase with wells
``MultiphasePoromechanicsConformingFractures``                            ``SolidMechanicsLagrangeContact``               compositional
``CompositionalMultiphaseReservoirPoromechanicsConformingFractures``      ``SolidMechanicsLagrangeContact``               compositional with wells
``MultiphasePoromechanicsConformingFracturesALM``                         ``SolidMechanicsAugmentedLagrangianContact``    compositional
``CompositionalMultiphaseReservoirPoromechanicsConformingFracturesALM``   ``SolidMechanicsAugmentedLagrangianContact``    compositional with wells
``SinglePhasePoromechanicsEmbeddedFractures``                             ``SolidMechanicsEmbeddedFractures``             single-phase
``OneWayCoupledFractureFlowContactMechanics``                             ``SolidMechanicsLagrangeContactBubbleStab``     single-phase
========================================================================= =============================================== ==========================

The solid and flow solvers are named with ``solidSolverName`` and ``flowSolverName``. The wells variants use a
reservoir-and-wells flow solver, for example ``SinglePhaseReservoir`` or ``CompositionalMultiphaseReservoir``.

All poromechanics solvers require a quasi-static solid solver. A thermal poromechanics solver requires a thermal flow
solver. ``stabilizationType="Local"`` is rejected.

The conforming fracture solvers support a single mesh target, with exactly one ``SurfaceElementRegion`` of type
``faceElement``. This region must be the fracture region of the contact solver.

Supported combinations
======================

The table lists what the code accepts. "Rejected" means that the code stops with an error. A blank restriction means
that no guard exists in the code, not that the combination has been validated.

=============================================== ============================= ============================= ===============================================
Solver                                          Thermal                       Coupling                      ``preconditionerType="mgr"`` with ``FullyImplicit``
=============================================== ============================= ============================= ===============================================
SP conforming, LM                               accepted                      FIM or sequential             ``singlePhasePoromechanicsConformingFractures``. Rejected if thermal.
SP conforming, LM, wells                        accepted                      FIM or sequential             rejected
SP conforming, ALM                              accepted                      FIM or sequential             ``singlePhasePoromechanicsConformingFracturesALM``. Rejected if thermal.
SP conforming, ALM, wells                       accepted                      FIM or sequential             ``singlePhasePoromechanicsConformingFracturesALMReservoirFVM``. Rejected if thermal.
MP conforming, LM, with or without wells        rejected                      FIM or sequential             rejected
MP conforming, ALM, with or without wells       rejected                      sequential only               not applicable
SP embedded (EFEM)                              accepted                      FIM or sequential             ``singlePhasePoromechanicsEmbeddedFractures``
One-way coupled with BubbleStab                 not applicable                sequential only               not applicable
=============================================== ============================= ============================= ===============================================

The checks are located as follows, relative to ``src/coreComponents/physicsSolvers/multiphysics``.

* SP conforming LM. The thermal MGR check is in ``SinglePhasePoromechanicsConformingFractures.cpp`` (``setMGRStrategy``).
  The MGR strategy is defined only for the single-phase flow solver without wells. The wells variant uses
  ``GEOS_MGR_STRATEGY_NOT_SUPPORTED`` in ``SinglePhasePoromechanicsConformingFractures.hpp``.
* SP conforming ALM. The strategy and the thermal check are in ``setMGRStrategy`` in
  ``SinglePhasePoromechanicsConformingFracturesALM.hpp``.
* MP conforming LM. The thermal check is in ``MultiphasePoromechanicsConformingFractures.cpp``. MGR is refused in
  ``MultiphasePoromechanicsConformingFractures.hpp``.
* MP conforming ALM. The thermal check is an input error in ``MultiphasePoromechanicsConformingFracturesALM.hpp``,
  where MGR is also refused. Fully implicit coupling is refused when the system is first assembled, in
  ``MultiphasePoromechanicsConformingFracturesALM.cpp``.
* SP EFEM. ``useStaticCondensation="1"`` on the contact solver is refused in
  ``SinglePhasePoromechanicsEmbeddedFractures.cpp``.
* One-way coupling. Fully implicit coupling is an input error in ``OneWayCoupledFractureFlowContactMechanics.cpp``.

With ``couplingType="Sequential"`` the coupled solver sets no MGR strategy of its own. Each subsolver uses its own
linear solver settings. See :ref:`MGR` for the strategies.

Fracture pressure on the faces
==============================

In the conforming solvers, the fluid pressure :math:`p` of a fracture element acts on both faces along the normal :math:`\bar{\mathbf{n}}`, with
opposite signs, so it pushes the faces apart. On each face it is distributed to the nodes with the nodal areas.
This force is assembled separately from the contact traction. The ``traction`` field therefore holds the contact
traction only, and the total normal stress on a face is the contact traction minus the pressure.

In a fully implicit solve the pressure term and its derivative with respect to the pressure enter the coupled
Jacobian. In a sequential solve, and during initialization, the ``SolidMechanicsLagrangeContact`` and
``SolidMechanicsAugmentedLagrangianContact`` solvers add it to the residual as a fixed
force computed from the current pressure.

``OneWayCoupledFractureFlowContactMechanics`` works differently. It runs the flow solver and the contact solver once
per step, then adds the fracture pressure to the normal component of the stored traction.

Aperture, hydraulic aperture and permeability
=============================================

Each fracture element is updated as follows.

#. The mechanical aperture is set to the normal jump, ``aperture`` :math:`= g_N`.
#. The hydraulic aperture :math:`a_h` is computed by the hydraulic aperture model from :math:`g_N`, the normal contact
   traction and the fracture state (see :ref:`ContactModels`).
#. The volume change is set so that the fracture volume becomes :math:`a_h` times the element area.
#. The porous solid of the fracture updates its porosity from the pressure. Its permeability model updates the
   permeability from the old and new hydraulic apertures, the jump and the traction.
#. The transmissibilities are recomputed with the new hydraulic aperture.

The conforming solvers run this update in ``updateState``, at the start of each step, and after each solid mechanics
solve in a sequential loop. The last two are skipped during initialization. The embedded solver runs it in
``updateState``.

The fracture ``materialList`` must contain a fluid, a porous solid, a friction law and a hydraulic aperture model, for
example ``{ water, faultFilling, fractureContact, hApertureModel }``. The porous solid of the fracture is a
``CompressibleSolid`` with a ``PressurePorosity`` model. Its permeability model is one of ``ConstantPermeability``,
``CarmanKozenyPermeability``, ``ExponentialDecayPermeability``, ``ParallelPlatesPermeability``,
``PressurePermeability``, ``SlipDependentPermeability`` or ``WillisRichardsPermeability``
(see :ref:`PermeabilityModels`).

``defaultAperture`` of the ``SurfaceElementRegion`` gives the initial aperture and the initial element volume. It is
also the default value of the ``hydraulicAperture`` field.

Initialization with faults
==========================

Each solver of the table except ``OneWayCoupledFractureFlowContactMechanics`` has an initialization task named after
it with the suffix ``Initialization``, for example ``SinglePhasePoromechanicsConformingFracturesALMInitialization``.
See :ref:`PoromechanicalInitialization` for the general procedure. With faults the task does the following.

#. It switches the solvers to stress initialization.
#. If ``resetDisplacements`` is 1, the default, it resets the displacements, the displacement jump, the slip and the
   bubble displacements to zero. The traction and the fracture state are kept.
#. It initializes the flow state and the bulk density, then runs the solid mechanics solver alone. The pressure is
   kept fixed. In the conforming solvers it acts on the fault faces as a fixed force.
#. It switches stress initialization off and resets the displacements again if ``resetDisplacements`` is 1.

The hydraulic aperture is not updated during these steps.

With ``SolidMechanicsAugmentedLagrangianContact``, the fault traction is set from the stress of the adjacent cells at
the start of each initialization step. On each side the stress is averaged over the layer of quadrature points nearest the face and projected on the
normal. The traction is the mean of the two sides. This step requires a ``Coulomb`` law with its cohesion and friction
coefficient. It stops with an error if the maximum principal stress of a cell is positive. It warns when the computed
traction is tensile or exceeds the Coulomb limit.

Pure solid mechanics tasks also exist: ``SolidMechanicsLagrangeContactInitialization``,
``SolidMechanicsAugmentedLagrangianContactInitialization`` and ``SolidMechanicsEmbeddedFracturesInitialization``.
They run the contact solver once in stress initialization mode, with the same displacement reset.
``SolidMechanicsLagrangeContactBubbleStab`` has no initialization task.

Parameters
==========

The following attributes are supported by ``SinglePhasePoromechanicsConformingFractures``:

.. include:: /docs/sphinx/datastructure/SinglePhasePoromechanicsConformingFractures.rst

The following attributes are supported by ``SinglePhasePoromechanicsConformingFracturesALM``:

.. include:: /docs/sphinx/datastructure/SinglePhasePoromechanicsConformingFracturesALM.rst

The following attributes are supported by ``MultiphasePoromechanicsConformingFractures``:

.. include:: /docs/sphinx/datastructure/MultiphasePoromechanicsConformingFractures.rst

The following attributes are supported by ``SinglePhasePoromechanicsEmbeddedFractures``:

.. include:: /docs/sphinx/datastructure/SinglePhasePoromechanicsEmbeddedFractures.rst

The following attributes are supported by ``OneWayCoupledFractureFlowContactMechanics``:

.. include:: /docs/sphinx/datastructure/OneWayCoupledFractureFlowContactMechanics.rst
