.. _inclinedFaultALM:


###########################################################
Inclined Fault in a Pressurized Reservoir (ALM)
###########################################################


**Context**

This example sets up a 3D poromechanical model of an inclined fault that offsets a reservoir layer. The fault is
modeled with the Augmented Lagrangian Method (ALM) for frictional contact, see :ref:`ContactMechanicsSolver`, coupled
sequentially with single-phase flow. One reservoir compartment is pressurized while the fault pressure is held at its
initial value, and the resulting stress change loads the fault.

The input files are small smoke decks that run in a few seconds. They are not a verification against an analytical
solution: their purpose is to show, on one geometry, how to build a fault model in GEOS with each of the two mesh
routes, with an injection well, with a plastic matrix and with fault strength read from the mesh. The companion pages
:ref:`stableVerticalFault` and :ref:`unstableVerticalFault` use the same solvers on a vertical fault and compare the
results with an analytical solution.


**Input files**

All decks are located in:

.. code-block:: console

  inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/

They share a base file and differ by one feature each:

.. code-block:: console

  ALM_inclinedFault_base.xml                           geometry, numerical methods, initial and boundary conditions, outputs
  ALM_inclinedFault_ISG_smoke.xml                      fault generated inside GEOS (internal surface generation), elastic matrix
  ALM_inclinedFault_ESG_smoke.xml                      fault read from a mesh file (external surface generation), elastic matrix
  ALM_inclinedFault_ISG_well_smoke.xml                 internal surface generation, injection through a well
  ALM_inclinedFault_ISG_DruckerPrager_smoke.xml        internal surface generation, Drucker-Prager matrix
  ALM_inclinedFault_ESG_friction_cohesion_smoke.xml    external surface generation, friction and cohesion per fault element

The meshes are in:

.. code-block:: console

  inputFiles/poromechanicsFractures/MESH/fault_contact_hex_mesh_with_node_sets.vtu
  inputFiles/poromechanicsFractures/MESH/fault_contact_hex.vtm

The file ``fault_contact_hex.vtm`` references the domain mesh ``fault_contact_hex_mesh_ids.vtu`` and the fault mesh
``fault_contact_hex_fault_ids.vtu``.


------------------------------------------------------------------
Description of the case
------------------------------------------------------------------

The domain is a box 4,000 m long in x, 2,000 m wide in y and 1,000 m thick in z, between depths of 2,500 m and
3,500 m (z from -3,500 m to -2,500 m). It is meshed with 17,980 hexahedra in four cell blocks:

- ``94_hexahedra``, the underburden, below about -3,100 m,
- ``95_hexahedra``, the overburden, above about -2,900 m,
- ``96_hexahedra``, the reservoir compartment east of the fault, between about -3,100 m and -2,800 m,
- ``97_hexahedra``, the reservoir compartment west of the fault, between about -3,200 m and -2,900 m.

The fault is a plane that dips 60 degrees and crosses the whole box. It cuts the x axis at about -289 m at the base of
the model and at about +289 m at its top, so the two reservoir compartments are offset by about 100 m across the
fault. The mesh has two element layers in y.

The matrix permeability is 1.0e-18 m² everywhere, so over the two seconds simulated, fluid hardly flows in the
matrix. The pressure of compartment 97 is raised from 35 MPa to 55 MPa while the fault pressure is held at 35 MPa.
In the well variant, the same 55 MPa reaches compartment 97 through an injection well instead, and the reservoir
compartments are made more permeable.

------------------------------------------------------------------
Mesh and fault generation
------------------------------------------------------------------

GEOS offers two routes to create the fault elements.

**Internal surface generation (ISG).** Only the domain mesh is imported. It carries a node set, ``f1_node_set``, that
marks the nodes of the fault plane:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_MESH -->
    :end-before: <!-- SPHINX_MESH_END -->

Two ``FieldSpecification`` blocks, ``separableFace`` and ``fault``, listed with the injection conditions further
below, flag the faces of this set as separable and set their ``ruptureState`` to 1. The ``SurfaceGenerator`` named
``SurfaceGen`` splits these faces at time zero, triggered by the ``SoloEvent`` named ``fracturingStep``. The new fault
elements are stored in the face block ``faceElementSubRegion`` of the region ``Fault``:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_ELEMENTREGIONS -->
    :end-before: <!-- SPHINX_ELEMENTREGIONS_END -->

**External surface generation (ESG).** The domain mesh and a fault mesh of 310 quadrilaterals are imported together
through ``fault_contact_hex.vtm``. The fault mesh is declared with ``faceBlocks="{ fracture }"``, and
``useGlobalIds="1"`` tells GEOS to use the global ids stored in the files:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ESG_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_MESH -->
    :end-before: <!-- SPHINX_MESH_END -->

The fault region then points to that face block with ``faceBlock="fracture"``, and the ESG decks need neither a
``SurfaceGenerator`` nor a fracturing event. The ``PackCollection`` tasks of the ESG decks also use
``ElementRegions/Fault/fracture`` as object path, where the ISG decks use ``ElementRegions/Fault/faceElementSubRegion``.

------------------------------------------------------------------
Constitutive laws
------------------------------------------------------------------

The elastic decks use the following models:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_MATERIAL -->
    :end-before: <!-- SPHINX_MATERIAL_END -->

- The matrix, ``porousRock``, is a ``PorousElasticIsotropic`` solid. Its solid model ``rock`` has a Young modulus of
  14.95 GPa and a Poisson ratio of 0.15. ``BiotPorosity`` with a grain bulk modulus of 71.2 GPa gives a Biot
  coefficient of 0.9, and the reference porosity is 0.3. ``ConstantPermeability`` sets 1.0e-18 m² in all directions.
- The fluid, ``water``, is a ``CompressibleSinglePhaseFluid`` with a density of 1,000 kg/m³ and a viscosity of
  1 mPa·s.
- The fault filling, ``faultFilling``, is a ``CompressibleSolidParallelPlatesPermeability`` model: a null solid, a
  ``PressurePorosity`` with porosity 1 and the ``ParallelPlatesPermeability`` model, which derives the fault
  permeability from the hydraulic aperture.
- The hydraulic aperture is given by ``HydraulicApertureTable`` through the table ``apertureTable``. The table is
  constant at 1 mm over its range, from -1 mm to 0, which matches the ``defaultAperture="1e-3"`` of the fault region.
- The fault strength, ``fractureContact``, is a ``Coulomb`` law with a cohesion of 0.1 MPa and a friction coefficient
  of 0.5.

------------------------------------------------------------------
Solvers
------------------------------------------------------------------

Four solvers are declared in the ``Solvers`` block of the ISG deck, the fourth one being the ``SurfaceGenerator``
described above:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_POROMECHANICSSOLVER -->
    :end-before: <!-- SPHINX_SINGLEPHASEFVM_END -->

**Coupled solver.** ``poroFractureSolver`` is a ``SinglePhasePoromechanicsConformingFracturesALM`` solver that couples
the flow solver ``singlePhaseFlowSolver`` with the contact mechanics solver ``fractureMechSolver`` on the regions
``Domain`` and ``Fault``. With ``couplingType="Sequential"``, each time step solves flow and mechanics one after the
other, and ``subcycling="1"`` makes the solver iterate between them. ``newtonTol="1e0"`` is the tolerance of this
outer loop and ``newtonMaxIter="10"`` its maximum number of iterations. ``initialDt="1"`` sets the first time step to
1 s. ``maxTimeStepCuts="1"`` allows a single attempt per time step, so a step that does not converge is not retried
with a smaller time step.

**Contact mechanics.** ``fractureMechSolver`` is a ``SolidMechanicsAugmentedLagrangianContact`` solver with the
quasi-static time integration and the first-order finite element space ``FE1``. The Lagrange multipliers, which are
the fault tractions, are updated at each Newton iteration (``simultaneous="1"``), and the non-symmetric part of the
contact Jacobian is dropped (``symmetric="1"``). Compared with the defaults of the solver, this deck raises the
tangential penalty factor ``iterPenaltyT`` from 0.1 to 10, the value of the normal factor ``iterPenaltyN``, and
tightens the sliding tolerances: ``tolJumpT="1.e-7"`` instead of 1.e-5 and ``tolTauLimit="1.e-02"`` instead of 0.05.
These settings make the stick and slip checks stricter, at the price of more configuration iterations, and
``maxNumConfigurationAttempts="50"`` leaves room for them. The Newton loop of the mechanics stops at a residual of
``newtonTol="1.0e-1"`` or after ``newtonMaxIter="20"`` iterations.

**Flow.** ``singlePhaseFlowSolver`` is a ``SinglePhaseFVM`` solver with the two-point flux approximation
``singlePhaseTPFA`` on the regions ``Domain`` and ``Fault``, so that the matrix and the fault exchange fluid.

All three solvers use GMRES preconditioned with algebraic multigrid and a relative tolerance of 1.0e-8. Gravity is
switched off with ``gravityVector="{0.0, 0.0, 0.0}"``.

------------------------------------------------
Discretization methods
------------------------------------------------

Mechanics uses linear finite elements, flow uses a two-point flux approximation:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_base.xml
  :language: xml
  :start-after: <!-- SPHINX_NUMERICAL -->
  :end-before: <!-- SPHINX_NUMERICAL_END -->

-----------------------------------
Initial and boundary conditions
-----------------------------------

The base file sets the initial state and the outer boundary conditions:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_base.xml
    :language: xml
    :start-after: <!-- SPHINX_BC -->
    :end-before: <!-- SPHINX_BC_END -->

- The initial pressure in the region ``Domain`` is 35 MPa, and the fault porosity is initialized to 1.
- The initial stress is set on the field ``rock_stress``, which holds the effective stress: -28.5 MPa in x and y and
  -38.5 MPa in z, compression being negative. With the Biot coefficient of 0.9 and the pressure of 35 MPa, the total
  stresses are -60 MPa horizontally and -70 MPa vertically.
- A compressive normal traction of 70 MPa, ``NormalTraction``, is applied on the top face ``zpos``, which balances
  the initial vertical total stress.
- The normal displacement is fixed on the lateral faces (``xneg``, ``xpos``, ``yneg``, ``ypos``) and on the bottom
  face ``zneg``.

The loading is set in each deck:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_INJECTION -->
    :end-before: <!-- SPHINX_INJECTION_END -->

A ``FieldSpecification`` without ``initialCondition="1"`` is applied at every time step. ``prescribedFaultPressure``
therefore holds the pressure of all fault elements at 35 MPa, and ``injection`` holds the pressure of all cells of
compartment 97 at 55 MPa. The commented ``depletion`` block is not active.

The ISG and Drucker-Prager decks also declare two ``SinglePhasePoromechanicsConformingFracturesALMInitialization``
tasks, but no event triggers them in these smoke decks.

------------------------------------------------
Variants
------------------------------------------------

**ESG.** ``ALM_inclinedFault_ESG_smoke.xml`` has the same physics as the ISG deck. Only the mesh route differs, as
described above.

**Injection well.** ``ALM_inclinedFault_ISG_well_smoke.xml`` replaces the prescribed pressure in compartment 97 by a
vertical injector:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_well_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_MESH -->
    :end-before: <!-- SPHINX_MESH_END -->

The ``InternalWell`` named ``well_injector`` runs from z = -2,500 m to z = -3,050 m at x = -1,000 m and y = 500 m, in
six well elements. Its single perforation, at ``distanceFromHead="550"``, lies at mid-thickness of compartment 97.
The well elements belong to the region ``wellRegion``, a ``WellElementRegion``.

The solvers change accordingly. The coupled solver becomes a ``SinglePhaseReservoirPoromechanicsConformingFracturesALM``
that points to ``reservoirAndWellsSolver``, a ``SinglePhaseReservoir`` solver coupling ``singlePhaseFlowSolver`` with
the well solver ``singlePhaseWellSolver``. That reservoir solver uses a direct linear solver. The ``WellManager`` holds
the well controls ``wellControls``: an injector under bottom-hole pressure control, with a ``MaximumBHPConstraint`` of
55 MPa at a reference elevation of -3,050 m and an ``InjectionVolumeRateConstraint`` of 1e10, high enough for the
pressure limit to control the well.

The loading block of this deck:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_well_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_INJECTION -->
    :end-before: <!-- SPHINX_INJECTION_END -->

- The permeability of compartments 96 and 97 is raised to 1.0e-13 m² in all directions, so that the injected fluid
  can spread in the reservoir.
- The fault pressure is no longer held. ``initialFaultPressure`` sets it to 35 MPa once, through the
  ``FieldApplicator`` task ``faultPressureApplicator``. That task runs right after the fracturing step, triggered by
  the ``SoloEvent`` named ``faultPressureInitialization``, because the fault elements do not exist yet when the initial
  conditions are applied. The fault pressure then evolves freely.

**Drucker-Prager matrix.** ``ALM_inclinedFault_ISG_DruckerPrager_smoke.xml`` replaces the elastic matrix by a
``PorousExtendedDruckerPrager`` solid, ``plasticRock``, see :ref:`DruckerPragerExtended`:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ISG_DruckerPrager_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_MATERIAL -->
    :end-before: <!-- SPHINX_MATERIAL_END -->

Its solid model, still named ``rock``, is an ``ExtendedDruckerPrager`` model with a bulk modulus of 3.33 GPa, a shear
modulus of 2.0 GPa, a cohesion of 6 MPa, initial and residual friction angles of 30 degrees and a hardening parameter
of 1.0. These elastic moduli differ from those of the elastic decks, so the Biot coefficient and the total initial
stresses differ as well.

**Friction and cohesion per fault element.** ``ALM_inclinedFault_ESG_friction_cohesion_smoke.xml`` uses the ESG route
and reads the fault strength from the fault mesh:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ESG_friction_cohesion_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_MESH -->
    :end-before: <!-- SPHINX_MESH_END -->

``surfacicFieldsToImport`` lists the cell arrays ``cohesion`` and ``frictionCoefficient`` of the fault mesh, and
``surfacicFieldsInGEOS`` maps them onto the fields ``fractureContact_cohesion`` and
``fractureContact_frictionCoefficient`` of the ``Coulomb`` law. In ``fault_contact_hex_fault_ids.vtu``, the cohesion
ranges from 0.5 MPa to 1.0 MPa and the friction coefficient from 0.4 to 0.466. The fault mesh gives a value for every
element, so these values replace the ``defaultCohesion`` and ``defaultFrictionCoefficient`` of ``fractureContact``. The VTK output adds both
fields with its ``fieldNames`` attribute, so the imported values can be checked:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ESG_friction_cohesion_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_OUTPUT -->
    :end-before: <!-- SPHINX_OUTPUT_END -->

------------------------------------------------
Schedule and outputs
------------------------------------------------

Every deck runs from 0 to ``maxTime="2.0"`` s. Starting from ``initialDt="1"``, this takes two time steps of 1 s
unless a step is cut. The events of the friction and cohesion deck show the schedule of the ESG decks. The ISG decks
add the ``fracturingStep`` event at time zero, and the well deck also adds ``faultPressureInitialization``:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ESG_friction_cohesion_smoke.xml
    :language: xml
    :start-after: <!-- SPHINX_EVENT -->
    :end-before: <!-- SPHINX_EVENT_END -->

The outputs are defined in the base file:

.. literalinclude:: ../../../../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_base.xml
    :language: xml
    :start-after: <!-- SPHINX_OUTPUT -->
    :end-before: <!-- SPHINX_OUTPUT_END -->

- VTK files with the root name ``faultModel``, written every 2 s.
- ``traction_history.hdf5`` and ``displacementJump_history.hdf5``, filled at every time step by the ``PackCollection``
  tasks ``tractionCollection`` and ``displacementJumpCollection``. They hold the traction and the displacement jump of
  every fault element, in the local frame of the element, together with the element centers.
- Restart files, written every 2 s (see :ref:`RestartOutput`).

------------------------------------------------
Running the case
------------------------------------------------

The integrated tests run each deck on 1 and 4 ranks. From the directory of the decks:

.. code-block:: console

  geos -i ALM_inclinedFault_ISG_smoke.xml
  mpirun -np 4 geos -i ALM_inclinedFault_ISG_smoke.xml -x 2 -y 2 -z 1

The same command lines apply to the four other decks.

------------------------------------------------
What to look at
------------------------------------------------

- In the VTK output, the region ``Fault`` carries the fields ``traction``, ``displacementJump`` and ``fractureState``
  of each fault element, and the region ``Domain`` carries ``pressure`` and ``rock_stress``. Comparing the fault
  tractions next to compartment 97 with those next to compartment 96 shows how the pressure change loads the fault.
- The two HDF5 files give the same fault quantities at every time step, for plotting along the fault.
- The log of ``fractureMechSolver`` reports, at each configuration iteration, the number of fault elements in each
  state (stick, slip, open), and the number of configuration and Newton iterations per time step.
- In the well variant, the log of ``wellControls`` reports the bottom-hole pressure and the injection rate.
- In the friction and cohesion variant, ``fractureContact_cohesion`` and ``fractureContact_frictionCoefficient`` in
  the VTK output show the values imported from the fault mesh.
