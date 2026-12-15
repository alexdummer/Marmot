Strain Gradient Particle
========================

Theory
------

The strain gradient particle is the RKPM particle of the strain gradient formulation
(:doc:`straingradientelasticity`). It is a point particle with direct nodal integration: it carries one
:doc:`straingradientmaterialpoint` at its center, which consumes any material of the
``Marmot::Materials::MaterialStrainGradientFiniteStrain`` interface, and integrates the weak form with its volume as the
weight. The particle interface is introduced in :doc:`meshfreeparticles`; the MPM counterpart of this formulation is
the :doc:`straingradientcell`.

The weak form of a strain gradient continuum contains the second gradients of the displacement and of the test
function. The particle therefore asks its approximation for the second gradients of the shape functions
(``Approximation::computeShapeFunctionsGradientsAndSecondGradients``, see :doc:`meshfreeapproximation`), and the
solution space must be :math:`C^1`-continuous:

- the kernel functions must be at least :math:`C^1`-continuous and provide their second derivatives, e.g. the cubic
  B-spline kernel (``KernelFunctionBSpline3rdOrderBoxed``, :math:`C^2`) or the quadratic one
  (``KernelFunctionBSpline2ndOrderBoxed``, :math:`C^1`);
- the basis of the reproducing kernel approximation should be at least of second order, such that constant strain
  gradients are reproduced; the supports of the kernels must then cover enough nodes for the quadratic moment matrix
  to be regular (more than two node spacings on a regular arrangement);
- the approximation with implicit gradients (``ReproducingKernelApproximationImplicit``) does not provide second
  gradients and refuses the particle.

Kinematics and weak form
^^^^^^^^^^^^^^^^^^^^^^^^

The configurations are those of the material point: the undeformed configuration :math:`\boldsymbol{X}`, the
intermediate configuration :math:`\boldsymbol{Y}` (the last accepted state) and the current configuration
:math:`\boldsymbol{x}`. The shape functions :math:`N_B` and their first and second gradients are evaluated at the
particle center in the intermediate configuration (``updateShapeFunctions``, also when the host assigns the kernel
functions), and the dofs :math:`\Delta q_{Bk}` are the displacement increments of the current step at the nodes
(kernel functions) of the particle. The material point receives

.. math::

   \Delta u_i = N_B\,\Delta q_{Bi}, \qquad
   \frac{\partial \Delta u_i}{\partial Y_M} = \frac{\partial N_B}{\partial Y_M}\,\Delta q_{Bi}, \qquad
   \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N}
     = \frac{\partial^2 N_B}{\partial Y_M \partial Y_N}\,\Delta q_{Bi},

and returns the generalized stress :math:`\tilde{\boldsymbol{s}}_i` conjugate to the first and second gradients
:math:`\boldsymbol{\gamma}_i` of the increment, per unit undeformed volume, with its tangent (see
:doc:`straingradientmaterialpoint`). With the undeformed volume :math:`V_0` and the undeformed density
:math:`\rho_0`, the residual is

.. math::

   r_{Ai} = \left( \tilde{s}_{i,M}\,\frac{\partial T_A}{\partial Y_M}
          + \tilde{s}_{i,MN}\,\frac{\partial^2 N_A}{\partial Y_M \partial Y_N} \right) V_0
          + \rho_0\,a_i\,T_A\,V_0 ,

where :math:`\tilde{s}_{i,M}` and :math:`\tilde{s}_{i,MN}` denote the parts of the generalized stress conjugate to the
first and to the second gradient. The test functions :math:`T_A` are the shape functions, unless the variationally
consistent integration (VCI, see :doc:`meshfreeparticles`) corrects their first gradients; the second gradients are not
corrected. With the gradients of a node collected in
:math:`\boldsymbol{g}_A = [\partial N_A/\partial Y_M;\ \partial^2 N_A/\partial Y_M \partial Y_N]` (and
:math:`\boldsymbol{g}^T_A` with the test gradients), the tangent is

.. math::

   \frac{\partial r_{Ai}}{\partial \Delta q_{Bk}} =
     g^T_{Aa}\,\frac{\partial \tilde{s}_{ia}}{\partial \gamma_{kb}}\,g_{Bb}\,V_0
     + \rho_0\,\frac{\partial a_i}{\partial \Delta u_k}\,T_A\,N_B\,V_0 .

It is exact, and it has no geometric part, since the generalized stress is conjugate to the gradients with respect to
the (fixed) intermediate configuration. The acceleration :math:`\boldsymbol{a}` follows from a Newmark-beta integration
of the displacement increment, as for the :doc:`displacementparticle`: for :math:`\beta = 0` (the default) the analysis
is quasi-static. The particle also provides a lumped mass :math:`\rho_0\,T_A\,V_0` and a lumped momentum
:math:`\rho_0\,T_A\,V_0\,\boldsymbol{v}`, and describes its stiffness with respect to the gradients of the increment to
a visitor (``describeStiffness``).

On acceptance of the increment the particle moves with the material: its center is the position of the material point
in the new intermediate configuration, and its volume there is :math:`V_0 \det\boldsymbol{F}_n`. The kernel functions
are moved by the host.

.. note::

   Direct nodal integration is exact only in the limit of many particles per kernel support. For accurate integration,
   the particles are best arranged as the points of a quadrature rule of the body, with the weights as their volumes
   (as in the benchmarks of :doc:`straingradientelasticity`), and are then distinct from the nodes that carry the
   kernel functions. The natural boundary conditions comprise tractions and double tractions; a free boundary is free of
   both. Essential boundary conditions (the displacement and, at a clamped boundary, its normal derivative) are imposed
   by the host.

Registered particles
--------------------

.. list-table::
   :header-rows: 1

   * - Name
     - Class
     - Dimension, shape
     - Integration
   * - ``StrainGradient/PlaneStrain/Point``
     - ``StrainGradientParticle<2>``
     - 2D, plane strain, point
     - direct nodal integration
   * - ``StrainGradient/3D/Point``
     - ``StrainGradientParticle<3>``
     - 3D, point
     - direct nodal integration

The node field is ``displacement``; the dofs are ordered node by node.

Supported loads
^^^^^^^^^^^^^^^

The body force ``BODYFORCE`` :math:`\boldsymbol b` is a dead load per unit undeformed volume,
:math:`r_{Ai} \mathrel{-}= T_A\,b_i\,V_0`; it has no tangent. A point particle has no faces: distributed loads are not
provided (``computeDistributedLoad`` throws). For VCI, the particle provides the boundary term
:math:`T_A\,P_C\,(N\,dA_Y)_i` in the intermediate configuration, as the point particle of the
:doc:`displacementparticle`.

Properties
----------

The properties are set in this order:

.. list-table::
   :header-rows: 1

   * - Name
     - Meaning
   * - ``VCI order``
     - order of the monomial basis :math:`P_C` used by the variationally consistent integration (default 0)
   * - ``newmark-beta beta``
     - Newmark parameter :math:`\beta` (0: no inertia)
   * - ``newmark-beta gamma``
     - Newmark parameter :math:`\gamma`

State variables
---------------

The particle carries the states of its :doc:`straingradientmaterialpoint` (including the material state).

Implementation
--------------

.. doxygenclass:: Marmot::Discretizations::Meshfree::StrainGradientParticle
   :allow-dot-graphs:
