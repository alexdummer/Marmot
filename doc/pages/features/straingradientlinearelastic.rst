.. _straingradientlinearelastic:

Strain gradient linear elasticity
=================================

Theory
------

The model is the geometrically linear, isotropic strain gradient elasticity with a single internal length :math:`l`
(the gradient elasticity model of Aifantis and of Altan & Aifantis, a special case of Mindlin's form II). With the
displacement gradient :math:`\boldsymbol H = \boldsymbol F - \boldsymbol I`, the infinitesimal strain
:math:`\varepsilon_{ij} = \tfrac12 (H_{ij} + H_{ji})` and its gradient
:math:`\varepsilon_{ij,k} = \tfrac12 (G_{ijk} + G_{jik})`, :math:`G_{ijk} = u_{i,jk}`, the strain energy density is

.. math::

   W = \tfrac12\,\varepsilon_{ij}\,C_{ijkl}\,\varepsilon_{kl}
     + \tfrac12\,l^2\,\varepsilon_{ij,m}\,C_{ijkl}\,\varepsilon_{kl,m},
   \qquad
   C_{ijkl} = \lambda\,\delta_{ij}\delta_{kl} + \mu\,(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}),

with the Lamé parameters :math:`\lambda` and :math:`\mu` that follow from Young's modulus :math:`E` and Poisson's
ratio :math:`\nu`. The stress and the double stress are the work conjugates of the strain and of its gradient,

.. math::

   \sigma_{ij} = C_{ijkl}\,\varepsilon_{kl}, \qquad
   Q_{ijk} = l^2\,C_{ijmn}\,\varepsilon_{mn,k} = l^2\,\sigma_{ij,k},

and the equilibrium equation of the model is

.. math::

   \left[ (1 - l^2 \nabla^2)\,\sigma_{ij} \right]_{,j} + b_i = 0 .

The internal length introduces a *size effect*: a structure whose dimensions are comparable to :math:`l` responds
stiffer than classical elasticity predicts, and strain concentrations are smoothed over a boundary layer of width
:math:`l`. For :math:`l = 0` classical linear elasticity is recovered. Analytical solutions that quantify the size
effect, and their numerical reproduction with RKPM and MPM, are collected in :doc:`straingradientelasticity`.

The model implements the interface ``Marmot::Materials::MaterialStrainGradientFiniteStrain`` (see
:doc:`straingradientelasticity`), in which the first Piola-Kirchhoff stress is the stress conjugate to the deformation
gradient; in the geometrically linear setting it is the Cauchy stress :math:`\boldsymbol\sigma`, and no distinction is
made between the configurations. The four tangents are constant, and the cross terms
:math:`\partial\boldsymbol P/\partial\boldsymbol G` and :math:`\partial\boldsymbol Q/\partial\boldsymbol F` vanish.
For finite strains, see :doc:`straingradienthyperelasticity`, which reduces to this model for small displacement
gradients.

Material properties
-------------------

The material is registered as ``STRAINGRADIENTLINEARELASTIC``.

.. list-table::
   :header-rows: 1
   :align: left

   * - **Index**
     - **Property**
     - **Description**
   * - 0
     - :math:`E`
     - Young's modulus (:math:`> 0`)
   * - 1
     - :math:`\nu`
     - Poisson's ratio (:math:`-1 < \nu < 0.5`)
   * - 2
     - :math:`l`
     - Internal length (:math:`\ge 0`)
   * - 3
     - :math:`\rho`
     - Density (optional)

The model has no state variables.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::StrainGradientLinearElastic
   :allow-dot-graphs:
