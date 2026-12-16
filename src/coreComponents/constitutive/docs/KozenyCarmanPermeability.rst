.. _KozenyCarmanPermeability:


####################################################
Kozeny-Carman Permeability Model
####################################################


Overview
======================

In the input file, this model is selected with the ``<CarmanKozenyPermeability>`` XML tag.

In the Kozeny-Carman model (see `ref`_), the permeability of a porous medium
is governed by several key parameters, including porosity, grain size, and grain shape:

.. math::
   k =  \frac{({s_{\epsilon}}{D_p})^2 {\phi}^3} {150({1-\phi})^2}

where :math:`s_{\epsilon}` is the sphericity of the particles, :math:`D_p` is the particle
diameter, :math:`\phi` is the porosity of the porous medium.


Remarks
======================

- In poromechanics (``Porous<Solid>CarmanKozenyPermeability``), the permeability is cell-centered: it is computed from
  the porosity averaged over the quadrature points of the element, with either the fully coupled or the sequential
  (fixed-stress) scheme.
- In the fully coupled scheme, the permeability is updated from the current porosity at each Newton iteration, but the
  derivative :math:`\partial k / \partial \phi` is not yet assembled into the Jacobian: the derivatives of the fluxes
  with respect to the displacement (through :math:`\partial \phi / \partial \epsilon_v`) and to the pressure (through
  :math:`\partial \phi / \partial p`) via the permeability are neglected. The residual is exact, so the converged
  solution is unaffected, but Newton may need more iterations when the permeability changes significantly within a
  time step. The derivative is computed and stored (``dPerm_dPorosity``) for a future implementation of these
  coupling terms. The same applies to flow-only simulations, where the derivative of the fluxes with respect to the
  pressure through the porosity is neglected.
- In the sequential (fixed-stress) scheme, the permeability is updated by the flow solver from the fixed-stress
  porosity, and it is lagged between the flow and mechanics steps of the sequential iterations.


Parameters
======================

The Kozeny-Carman Permeability Model can be called in the
``<Constitutive>`` block of the input XML file.
This permeability model must be assigned a unique name via the
``name`` attribute.
This name is used to assign the model to regions of the physical
domain via a ``materialList`` attribute in the ``<ElementRegions>``
block.

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/CarmanKozenyPermeability.rst



Example
=======================

.. code-block:: xml

   <Constitutive>
      ...
      <CarmanKozenyPermeability name="matrixPerm"
                                particleDiameter="0.0002"
                                sphericity="1.0"/>
      ...
   </Constitutive>

.. _ref: https://en.wikipedia.org/wiki/Kozeny%E2%80%93Carman_equation
