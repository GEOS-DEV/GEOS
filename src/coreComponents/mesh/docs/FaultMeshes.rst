.. _FaultMeshes:

Fault meshes
============

A fault or fracture is a ``SurfaceElementRegion`` in the ``<ElementRegions>`` block. Three ways exist to fill it.
For the conforming solvers the fault is a set of mesh faces, either split by the ``SurfaceGenerator`` at the start of
the run or read from the mesh file as a face block. For the embedded solver the fault cuts the cells and is built by
the ``EmbeddedSurfaceGenerator``. The contact solvers are described in :ref:`FaultModeling`.

``defaultAperture`` is required on every ``SurfaceElementRegion`` and must be positive. It sets the initial aperture and
the initial element volume, aperture times area. The ``materialList`` of the region holds the contact models
(see :ref:`ContactModels`) and, in the coupled solvers, the fluid and the porous solid of the fracture.

Conforming fault split by the surface generator
-----------------------------------------------

The fault faces are internal faces of the mesh. The mesh file provides a node set on the fault. A face belongs to the
face set of the same name when all its nodes belong to the node set.

.. literalinclude:: ../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/verticalFault_stable_ISG_benchmark.xml
  :language: xml
  :start-after: <!-- SPHINX_MESH -->
  :end-before: <!-- SPHINX_MESH_END -->

Two face fields mark the faces to split. ``isFaceSeparable`` set to 1 allows a face to be split. ``ruptureState`` set
to 1 marks the faces that the surface generator splits.

.. literalinclude:: ../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/verticalFault_stable_ISG_benchmark.xml
  :language: xml
  :start-after: <!-- SPHINX_FAULT -->
  :end-before: <!-- SPHINX_FAULT_END -->

The ``SurfaceGenerator`` duplicates the nodes of the marked faces and creates one fracture element per pair of faces
in the region named by ``fractureRegion``, which defaults to ``Fracture``. ``initialRockToughness`` is required.
A very large value, such as 1e60, keeps the fracture from propagating beyond the marked faces.

.. literalinclude:: ../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/verticalFault_stable_ISG_benchmark.xml
  :language: xml
  :start-after: <!-- SPHINX_SURFACEGENERATOR -->
  :end-before: <!-- SPHINX_SURFACEGENERATOR_END -->

The surface generator is run once at the start of the simulation, with a ``SoloEvent`` whose target is the surface
generator, placed before the other events.

Conforming fault read from the mesh
-----------------------------------

A ``vtm`` multiblock file can contain the fault as a face block. The block is listed in ``faceBlocks`` of the
``VTKMesh``.

.. literalinclude:: ../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/verticalFault_stable_ESG_benchmark.xml
  :language: xml
  :start-after: <!-- SPHINX_MESH -->
  :end-before: <!-- SPHINX_MESH_END -->

The ``SurfaceElementRegion`` names the face block with ``faceBlock``. No surface generator is needed.

.. literalinclude:: ../../../../inputFiles/poromechanicsFractures/Contact/AugmentedLagrangianMultipliers/ALM_inclinedFault_ESG_smoke.xml
  :language: xml
  :start-after: <!-- SPHINX_ELEMENTREGIONS -->
  :end-before: <!-- SPHINX_ELEMENTREGIONS_END -->

Embedded fault
--------------

The ``SurfaceElementRegion`` of an embedded fault has ``subRegionType="embeddedElement"``.

.. literalinclude:: ../../../../inputFiles/efemFractureMechanics/Sneddon_embeddedFrac_base.xml
  :language: xml
  :start-after: <!-- SPHINX_SNEDDON_REGIONS-->
  :end-before: <!-- SPHINX_SNEDDON_REGIONS_END -->

The ``EmbeddedSurfaceGenerator`` intersects the cells with the geometric objects listed in ``targetObjects``, for
example a ``Rectangle`` in the ``<Geometry>`` block. ``targetObjects`` is required. ``fractureRegion`` names the
region that receives the embedded elements and defaults to ``FractureRegion``.

.. literalinclude:: ../../../../inputFiles/efemFractureMechanics/Sneddon_embeddedFrac_smoke.xml
  :language: xml
  :start-after: <!-- SPHINX_SNEDDON_SOLVER -->
  :end-before: <!-- SPHINX_SNEDDON_SOLVER_END -->

Parameters
----------

The following attributes are supported by ``SurfaceElementRegion``:

.. include:: /docs/sphinx/datastructure/SurfaceElementRegion.rst

The following attributes are supported by ``SurfaceGenerator``:

.. include:: /docs/sphinx/datastructure/SurfaceGenerator.rst

The following attributes are supported by ``EmbeddedSurfaceGenerator``:

.. include:: /docs/sphinx/datastructure/EmbeddedSurfaceGenerator.rst
