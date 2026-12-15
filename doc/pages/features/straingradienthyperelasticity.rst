.. _straingradienthyperelasticity:

Strain gradient hyperelasticity
===============================

Theory
------

The model is an isotropic strain gradient hyperelasticity at finite strains with a single internal length :math:`l`:
a compressible neo-Hooke potential of the deformation gradient :math:`F_{iJ} = \partial x_i/\partial X_J` and a
quadratic potential of the gradient of the Green-Lagrange strain. With the right Cauchy-Green tensor
:math:`C_{IJ} = F_{iI} F_{iJ}`, the Green-Lagrange strain :math:`E_{IJ} = \tfrac12 (C_{IJ} - \delta_{IJ})` and the
gradient of the deformation gradient :math:`G_{iJK} = \partial F_{iJ}/\partial X_K`, the strain gradient is

.. math::

   \mathcal{E}_{IJK} = E_{IJ,K} = \tfrac12 \left( F_{iI}\,G_{iJK} + F_{iJ}\,G_{iIK} \right),

and the strain energy density per unit undeformed volume reads

.. math::

   W(\boldsymbol F, \boldsymbol G) = \frac{G}{2}\left( \bar I_1 - 3 \right)
     + \frac{K}{8}\left( J - \frac{1}{J} \right)^2
     + \tfrac12\,l^2\,\mathcal{E}_{IJM}\,C^0_{IJKL}\,\mathcal{E}_{KLM},
   \qquad
   C^0_{IJKL} = \lambda\,\delta_{IJ}\delta_{KL} + \mu\,(\delta_{IK}\delta_{JL} + \delta_{IL}\delta_{JK}),

with :math:`J = \det\boldsymbol F`, :math:`\bar I_1 = J^{-2/3}\,\mathrm{tr}\,\boldsymbol C`, the bulk modulus
:math:`K`, the shear modulus :math:`G` and the Lamé parameters :math:`\lambda = K - \tfrac23 G`, :math:`\mu = G` of
the linearized model. The first two terms are the compressible neo-Hooke model of Pence & Gou (variant B), i.e.
:doc:`compressiblehyperelasticity` with the isochoric part ``NeoHooke`` and the volumetric part ``DollSchweizerhof``
(:math:`\alpha = 1`, :math:`\beta = 3`), evaluated with the shared energy density functions. The gradient term depends
on :math:`\boldsymbol F` and :math:`\boldsymbol G` only through :math:`\boldsymbol C` and its gradient, so the model
is objective: the energy is invariant under superposed rigid body motions.

With the second Piola-Kirchhoff stress :math:`\boldsymbol S = 2\,\partial\Psi/\partial\boldsymbol C` of the neo-Hooke
part and the double stress conjugate to the strain gradient,

.. math::

   \Xi_{IJK} = \frac{\partial W}{\partial \mathcal{E}_{IJK}}
     = l^2 \left( \lambda\,\delta_{IJ}\,\mathcal{E}_{MMK} + 2\mu\,\mathcal{E}_{IJK} \right),

the first Piola-Kirchhoff stress and the double stress of the interface
``Marmot::Materials::MaterialStrainGradientFiniteStrain`` (see :doc:`straingradientelasticity`) are

.. math::

   P_{iJ} = \frac{\partial W}{\partial F_{iJ}} = F_{iI}\,S_{IJ} + \Xi_{JMK}\,G_{iMK}, \qquad
   Q_{iJK} = \frac{\partial W}{\partial G_{iJK}} = F_{iI}\,\Xi_{IJK} .

All four tangents :math:`\partial\boldsymbol P/\partial\boldsymbol F`, :math:`\partial\boldsymbol P/\partial\boldsymbol G`,
:math:`\partial\boldsymbol Q/\partial\boldsymbol F` and :math:`\partial\boldsymbol Q/\partial\boldsymbol G` are
evaluated in closed form.

Properties of the model
^^^^^^^^^^^^^^^^^^^^^^^

- A homogeneous deformation has no double stress and the stress of the classical neo-Hooke model; for :math:`l = 0`
  the model is the classical one.
- For small displacement gradients the model reduces to :doc:`straingradientlinearelastic` with the same internal
  length and :math:`E = 9KG/(3K + G)`, :math:`\nu = (3K - 2G)/(2(3K + G))`.
- In contrast to the linear model, the gradient stiffness depends on the deformation, since the gradient of the
  Green-Lagrange strain is weighted with :math:`\boldsymbol F`. For a bar in uniaxial strain with the stretch
  :math:`s = 1 + u'`, the gradient part of the energy is :math:`\tfrac12 l^2 (\lambda + 2\mu)\,s^2\,u''^2`; for a
  sheared layer with the shear :math:`\gamma = u'` it is
  :math:`\tfrac12 l^2 \left( \mu + (\lambda + 2\mu)\,\gamma^2 \right) u''^2`. The size effect is therefore stronger in
  tension and in shear and weaker in compression than the linear model predicts (see the finite-strain benchmarks in
  :doc:`straingradientelasticity`).

The module test verifies the stresses as derivatives of the energy and the four tangents against numerical
differentiation, the objectivity, the closed-form solutions of uniaxial strain and simple shear with a strain gradient,
and the reduction to the neo-Hooke model and to the linear strain gradient model.

Material properties
-------------------

The material is registered as ``STRAINGRADIENTHYPERELASTICITY``.

.. list-table::
   :header-rows: 1
   :align: left

   * - **Index**
     - **Property**
     - **Description**
   * - 0
     - :math:`K`
     - Bulk modulus (:math:`> 0`)
   * - 1
     - :math:`G`
     - Shear modulus (:math:`> 0`)
   * - 2
     - :math:`l`
     - Internal length (:math:`\ge 0`)
   * - 3
     - :math:`\rho`
     - Density (optional)

The model has no state variables.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::StrainGradientHyperelasticity
   :allow-dot-graphs:
