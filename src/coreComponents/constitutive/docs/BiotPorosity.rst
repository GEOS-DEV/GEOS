.. _BiotPorosity:


####################################################
Biot Porosity Model
####################################################


Overview
======================

According to the linear thermoporoelasticity theory `(Coussy, 2004) <https://onlinelibrary.wiley.com/doi/book/10.1002/0470092718>`__ , the porosity (pore volume), :math:`\phi`, can be computed as

.. math::
   \phi = \phi_{ref} + \alpha ( \epsilon_v - \epsilon_{v,\,ref} ) + (p - p_{ref}) / N - 3 \beta_{\phi} (T - T_{ref}).

Here, :math:`\phi_{ref}` is the porosity at a reference state with pressure :math:`p_{ref}` and
volumetric strain :math:`\epsilon_{v,\,ref}`. Additionally, :math:`\alpha` is the Biot coefficient,
:math:`\epsilon_v` is the volumetric strain, :math:`p` is the fluid pressure, :math:`N = \frac{K_s}{\alpha - \phi_{ref}}`, where :math:`{K_s}` is the grain bulk modulus,
:math:`T_{ref}` is the reference temperature and :math:`\beta_{\phi} = \beta_s ( \alpha - \phi_{ref} )`, where :math:`{\beta_s}` is the solid matrix thermal expansion coefficient.


The linear update does not keep the porosity positive. If the rock is compacted by more than its porosity (for example
a soft skeleton with incompressible grains in a cell of very low porosity), the update gives a negative porosity, that is a negative pore volume.
By default, the simulation stops with an error at the end of the time step in which the porosity is negative in a converged state.
The error message tells where the porosity is negative. The data must then be checked: the stiffness of a cell should be consistent with its porosity.

To continue the simulation, the attribute ``minimumPorosity`` bounds the porosity from below, for example ``minimumPorosity="1e-6"``.
Where the bound is active, the derivatives of the porosity vanish and the porosity stays at the bound.
The bound changes the solution in these cells, and the Newton convergence in these cells is slower than without the bound.
A bound of exactly zero is not accepted as a useful bound: the value 0 (default) means no bound.


Parameters
======================

The Biot Porosity Model can be called in the
``<Constitutive>`` block of the input XML file.
This porosity model must be assigned a unique name via the
``name`` attribute.
This name is used to assign the model to regions of the physical
domain via a ``materialList`` attribute in the ``<ElementRegions>``
block.

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/BiotPorosity.rst

Example
=======================

.. code-block:: xml

   <Constitutive>
      ...
      <BiotPorosity name="rockPorosity"
                    grainBulkModulus="1.0e27"
                    defaultReferencePorosity="0.3"/>
      ...
   </Constitutive>