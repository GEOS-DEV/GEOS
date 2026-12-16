.. _FrictionlessContact:

Frictionless contact
============================

The ``FrictionlessContact`` law has a zero limit tangential traction. A closed element carries normal traction only and
slides freely.

In ``SolidMechanicsEmbeddedFractures`` an element is open when its normal jump exceeds ``displacementJumpThreshold``
and in the stick state otherwise. The threshold defaults to the machine epsilon.

Example
-------

.. code-block:: xml

  <Constitutive>
    <FrictionlessContact
      name="fractureContact"/>
  </Constitutive>

Parameters
----------

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/FrictionlessContact.rst
