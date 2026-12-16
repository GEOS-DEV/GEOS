.. _ExampleTFrac:


####################################################
Fracture Intersection Problem
####################################################


**Context**

In this example, two fractures intersecting at a right angle are simulated using a Lagrange contact model in a 2D infinite domain and subjected to a constant uniaxial compressive remote stress. Numerical solutions based on the symmetric-Galerkin boundary element
method `(Phan et al., 2003)  <https://onlinelibrary.wiley.com/doi/10.1002/nme.707>`__ is used to verify the accuracy of the GEOS results for the normal traction, normal opening, and shear slippage on the fracture surfaces, considering frictional contact and fracture-fracture interaction. In this example, the ``TimeHistory`` function and a Python script are used to output and post-process multi-dimensional data (traction and displacement on the fracture surfaces).


**Input file**

Everything required is contained within these xml files located at:

.. code-block:: console

  inputFiles/lagrangianContactMechanics/TFrac_base.xml

.. code-block:: console

  inputFiles/lagrangianContactMechanics/TFrac_benchmark.xml

.. code-block:: console

  inputFiles/lagrangianContactMechanics/ContactMechanics_TFrac_benchmark.xml


------------------------------------------------------------------
Description of the case
------------------------------------------------------------------

We simulate two intersecting fractures under a remote compressive stress constraint, as shown below. The two fractures sit in an infinite, homogeneous, isotropic, and elastic medium. The vertical fracture is internally pressurized and perpendicularly intersects the middle of the horizontal fracture. A combination of uniaxial compression, frictional contact, and opening of the vertical fracture causes mechanical deformations of the surrounding rock, thus leads to sliding of the horizontal fracture. For verification purposes, a plane strain deformation and Coulomb failure criterion are considered in this numerical model.


.. _problemSketchIntersectFracFig:
.. figure:: sketch.png
   :align: center
   :width: 500
   :figclass: align-center

   Sketch of the problem `(Phan et al., 2003)  <https://onlinelibrary.wiley.com/doi/10.1002/nme.707>`__


To simulate this problem, we use a Lagrange contact model. Displacement and stress fields on the fracture plane are calculated numerically. Predictions of the normal traction and slip along the sliding fracture and mechanical aperture of the pressurized fracture are compared with the corresponding literature work `(Phan et al., 2003)  <https://onlinelibrary.wiley.com/doi/10.1002/nme.707>`__. 



For this example, we focus on the ``Mesh``,
the ``Constitutive``, and the ``FieldSpecifications`` tags.

------------------------------------------------------------------
Mesh
------------------------------------------------------------------

The following figure shows the mesh used in this problem.


.. _problemMeshIntersectFracFig:
.. figure:: mesh.png
   :align: center
   :width: 500
   :figclass: align-center

   Generated mesh

This mesh was created using the internal mesh generator as parametrized in the ``InternalMesh`` XML tag. 
The mesh contains 300 x 300 x 2 eight-node brick elements in the x, y, and z directions respectively. 
Such eight-node hexahedral elements are defined as ``C3D8`` elementTypes, and their collection forms a mesh
with one group of cell blocks named here ``cb1``. 


.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/TFrac_benchmark.xml
    :language: xml
    :start-after: <!-- SPHINX_MESH -->
    :end-before: <!-- SPHINX_MESH_END -->


Refinement is necessary to conform with the fracture geometry specified in the ``Geometry`` section.


.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/TFrac_base.xml
    :language: xml
    :start-after: <!-- SPHINX_GEOMETRY -->
    :end-before: <!-- SPHINX_GEOMETRY_END -->


------------------------
Solid mechanics solver
------------------------

The ``Solvers`` tag in the XML file is used to list and parameterize the solvers.

The rock and fracture deformations are solved together by a single solver, ``SolidMechanicsLagrangeContact``, called here
``lagrangiancontact``. Its unknowns are the displacement of the rock and the traction on the fracture, which acts as the
Lagrange multiplier of the contact constraint. Its ``targetRegions`` include both the continuum region ``Region`` and
the discontinuum region ``Fracture``. The rock is discretized with the finite element space ``FE1``, defined in the
``NumericalMethods`` section. The problem is quasi-static, which is the only time integration option accepted by the
contact solvers.

The solver does not name its constitutive models. The solid model of ``Region`` and the contact law of ``Fracture``
are taken from the ``materialList`` of each region in the ``ElementRegions`` section, as described below.

The attribute ``stabilizationName`` is required. It names a finite volume discretization, here the
``TwoPointFluxApproximation`` called ``TPFAstabilization`` defined in the ``NumericalMethods`` section. The connections
of its stencil between neighboring fracture elements are used to stabilize the traction field.

.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/ContactMechanics_TFrac_benchmark.xml
  :language: xml
  :start-after: <!-- SPHINX_SOLVER -->
  :end-before: <!-- SPHINX_SOLVER_END -->

Before the first time step, the ``preFracture`` event runs the ``SurfaceGenerator`` solver, called here ``SurfaceGen``,
once. It splits the mesh along the faces whose ``ruptureState`` is set to 1 in the ``FieldSpecifications`` section and
creates the fracture elements of the region ``Fracture``.

.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/TFrac_benchmark.xml
  :language: xml
  :start-after: <!-- SPHINX_SOLVER -->
  :end-before: <!-- SPHINX_SOLVER_END -->


------------------------------
Constitutive laws
------------------------------

For this problem, we simulate the elastic deformation and fracture slippage caused by the uniaxial compression.
A homogeneous and isotropic domain with one solid material is assumed, and its mechanical properties are specified in the ``Constitutive`` section. 

Fracture surface slippage is assumed to be governed by the Coulomb failure criterion. The contact constitutive law is
the ``Coulomb`` block named ``frictionLaw``, with ``defaultCohesion="0.0"`` and
``defaultFrictionCoefficient="0.577350269"``, which corresponds to a friction angle of 30 degrees.

Each model is assigned to a region through the ``materialList`` attribute in the ``ElementRegions`` section:
``rock`` is listed in the ``CellElementRegion`` named ``Region`` and ``frictionLaw`` in the ``SurfaceElementRegion``
named ``Fracture``. The contact solver finds the contact law of the fracture elements in this list.

.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/TFrac_base.xml
    :language: xml
    :start-after: <!-- SPHINX_MATERIAL -->
    :end-before: <!-- SPHINX_MATERIAL_END -->


The isotropic elastic model ``ElasticIsotropic`` is used to simulate the mechanical behavior of ``rock``.

All constitutive parameters such as density, bulk modulus, and shear modulus are specified in the International System of Units.


------------------------------
Time history function
------------------------------

In the ``Tasks`` section, ``PackCollection`` tasks are defined to collect time history information from fields. 
Either the entire field or specified named sets of indices in the field can be collected. 
In this example, ``tractionCollection`` and ``displacementJumpCollection`` tasks are specified to output the local traction ``fieldName="traction"`` and relative displacement ``fieldName="displacementJump"`` on the fracture surface.

.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/TFrac_base.xml
    :language: xml
    :start-after: <!-- SPHINX_TASKS -->
    :end-before: <!-- SPHINX_TASKS_END -->

These two tasks are triggered using the ``Event`` manager with a ``PeriodicEvent`` defined for these recurring tasks. 
GEOS writes two files named after the string defined in the ``filename`` keyword and formatted as HDF5 files (displacementJump_history.hdf5 and traction_history.hdf5). The TimeHistory file contains the collected time history information from each specified time history collector.
This information includes datasets for the simulation time, element center defined in the local coordinate system, and the time history information.
A Python script is used to read and plot any specified subset of the time history data for verification and visualization. 


-----------------------------------------------------------
Initial and boundary conditions
-----------------------------------------------------------

The next step is to specify fields, including:

  - The initial value (the remote compressive stress needs to be initialized),
  - The boundary conditions (traction loaded on the vertical fracture and the constraints of the outer boundaries have to be set).

In this tutorial, we specify an uniaxial vertical stress ``SigmaY`` (:math:`\sigma_y` = -1.0e8 Pa). 
A compressive traction ``NormalTraction`` (:math:`P_{in}` = -1.0e8 Pa) is applied at the surface of vertical fracture.
The remaining parts of the outer boundaries are subjected to roller constraints.  
These boundary conditions are set up through the ``FieldSpecifications`` section.


.. literalinclude:: ../../../../../../../inputFiles/lagrangianContactMechanics/TFrac_base.xml
    :language: xml
    :start-after: <!-- SPHINX_BC -->
    :end-before: <!-- SPHINX_BC_END -->


Note that the remote stress and internal fracture pressure has a negative value, due to the negative sign convention for compressive stresses in GEOS. 

 
The parameters used in the simulation are summarized in the following table.

+------------------+-------------------------+------------------+--------------------+
| Symbol           | Parameter               | Unit             | Value              |
+==================+=========================+==================+====================+
| :math:`K`        | Bulk Modulus            | [GPa]            | 38.89              |
+------------------+-------------------------+------------------+--------------------+
| :math:`G`        | Shear Modulus           | [GPa]            | 29.17              |
+------------------+-------------------------+------------------+--------------------+
| :math:`\sigma_y` | Remote Stress           | [MPa]            | -100.0             |
+------------------+-------------------------+------------------+--------------------+
| :math:`P_{in}`   | Internal Pressure       | [MPa]            | -100.0             |
+------------------+-------------------------+------------------+--------------------+
| :math:`\theta`   | Friction Angle          | [Degree]         | 30.0               |
+------------------+-------------------------+------------------+--------------------+
| :math:`L_h`      | Horizontal Frac Length  | [m]              | 50.0               |
+------------------+-------------------------+------------------+--------------------+
| :math:`L_v`      | Vertical Frac Length    | [m]              | 100.0              |
+------------------+-------------------------+------------------+--------------------+

---------------------------------
Inspecting results
---------------------------------

We request VTK-format output files and use Paraview to visualize the results.
The following figure shows the distribution of :math:`\sigma_{xx}` in the computational domain.

.. _problemVerificationIntersectFracFig1:
.. figure:: sxx.png
   :align: center
   :width: 1000
   :figclass: align-center

   Simulation result of :math:`\sigma_{xx}`


The next figure shows the distribution of relative shear displacement values along the surface of two intersected fractures.

.. _problemVerificationIntersectFracFig2:
.. figure:: slip.png
   :align: center
   :width: 1000
   :figclass: align-center

   Simulation result of fracture slip 


The figure below compares the results from GEOS (marks) and the corresponding literature reference solution (solid curves) for the normal traction and slip distributions along the horizontal fracture and opening of the vertical fracture. GEOS reliably captures the mechanical interactions between two intersected fractures and shows excellent agreement with the reference solution. Due to sliding of the horizontal fracture, GEOS prediction as well as the reference solution on the normal opening of pressurized vertical fracture deviates away from Sneddon's analytical solution, especially near the intersection point. 


.. plot:: docs/sphinx/advancedExamples/validationStudies/faultMechanics/intersectFrac/intersectFracFigure.py





------------------------------------------------------------------
To go further
------------------------------------------------------------------


**Feedback on this example**

For any feedback on this example, please submit a `GitHub issue on the project's GitHub page <https://github.com/GEOS-DEV/GEOS/issues>`_.






