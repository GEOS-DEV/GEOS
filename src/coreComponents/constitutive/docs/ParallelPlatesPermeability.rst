.. _ParallelPlatesPermeability:


####################################################
Parallel Plates Permeability Model
####################################################


Overview
======================

The parallel plates permeability model defines the relationship between the hydraulic
fracture aperture and its corresponding permeability following the classic lubrication model (`Witherspoon et al.`_ ).
In this model, the two fracture walls are assumed to be smooth and parallel to each other and separated by a uniform aperture.

.. math::
   k =  \frac{a^2}{12}

where :math:`a` denotes the hydraulic fracture aperture, in m, and :math:`k` is the fracture permeability, in m\ :sup:`2`.
The same value is assigned to the two in-plane permeability components of each fracture element.

The flux between two fracture elements uses a transmissibility that is also proportional to the hydraulic aperture,
so the fracture transmissivity scales with :math:`a^3/12`: this is the cubic law.

The third permeability component is the one normal to the fracture plane. It is used in the connections between a
fracture element and the neighboring matrix cells. If ``transversalPermeability`` is not specified, this component is
also updated as :math:`a^2/12`. If it is specified, this component is set to the given value and kept constant.



Parameters
======================

The Parallel Plates Permeability Model can be called in the
``<Constitutive>`` block of the input XML file.
This permeability model must be assigned a unique name via the
``name`` attribute.
It is not listed directly in the ``materialList`` of a region. Its name is given to the ``permeabilityModelName``
attribute of a porous solid model, together with a porosity model and a solid model, for example:

.. code-block:: xml

  <CompressibleSolidParallelPlatesPermeability
    name="fractureFilling"
    solidModelName="nullSolid"
    porosityModelName="fracturePorosity"
    permeabilityModelName="fracturePerm"/>

  <ParallelPlatesPermeability
    name="fracturePerm"/>

The name of this porous solid model, here ``fractureFilling``, is then listed in the ``materialList`` attribute of the
``SurfaceElementRegion`` that holds the fracture, in the ``<ElementRegions>`` block.

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/ParallelPlatesPermeability.rst


.. _Witherspoon et al.: https://agupubs.onlinelibrary.wiley.com/doi/pdf/10.1029/WR016i006p01016
