Strain gradient elasticity
==========================

Marmot provides a displacement formulation of strain gradient (second gradient) continua for the two meshfree methods
(:doc:`meshfree`), at small and at finite strains. Its strain energy depends on the gradient of the strain in addition
to the strain, which introduces an internal length :math:`l` and with it *size effects*: a structure whose dimensions
are comparable to :math:`l` responds stiffer than the classical continuum predicts, and strain concentrations are
smoothed over boundary layers of the width :math:`l`.

The formulation consists of

.. list-table::
   :header-rows: 1

   * - Component
     - Module
     - Documentation
   * - material interface ``Marmot::Materials::MaterialStrainGradientFiniteStrain`` and its factory
     - ``core/MarmotFiniteStrainMechanicsCore``
     - this page
   * - materials ``STRAINGRADIENTLINEARELASTIC`` (small strains), ``STRAINGRADIENTHYPERELASTICITY`` (finite strains),
       ``STRAINGRADIENTVONMISES`` (small strains, plasticity with softening), ``STRAINGRADIENTFINITESTRAINVONMISES``
       (finite strains, plasticity with softening) and ``STRAINGRADIENTVONMISESDAMAGE`` (small strains, ideal
       plasticity with damage)
     - ``materials/StrainGradientLinearElastic``, ``materials/StrainGradientHyperelasticity``,
       ``materials/StrainGradientVonMises``, ``materials/StrainGradientFiniteStrainVonMises``,
       ``materials/StrainGradientVonMisesDamage``
     - :doc:`straingradientlinearelastic`, :doc:`straingradienthyperelasticity`, :doc:`straingradientvonmises`,
       :doc:`straingradientfinitestrainvonmises`, :doc:`straingradientvonmisesdamage`
   * - material point (the carrier of the material state)
     - ``materialpoints/StrainGradientMaterialPoint``
     - :doc:`straingradientmaterialpoint`
   * - B-spline cells of order 2 and 3 (MPM)
     - ``cells/StrainGradientCell``
     - :doc:`straingradientcell`
   * - point particles (RKPM)
     - ``particles/StrainGradientParticle``
     - :doc:`straingradientparticle`
   * - second gradients of the B-splines and of the reproducing kernel shape functions
     - ``core/MarmotMeshfreeCore``
     - :doc:`meshfreecells`, :doc:`meshfreeapproximation`

Theory
------

A strain gradient material has a strain energy density :math:`W(\boldsymbol F, \boldsymbol G)` per unit undeformed
volume, which depends on the deformation gradient and on its gradient with respect to the undeformed configuration,

.. math::

   F_{iJ} = \frac{\partial x_i}{\partial X_J}, \qquad
   G_{iJK} = \frac{\partial F_{iJ}}{\partial X_K} = \frac{\partial^2 x_i}{\partial X_J \partial X_K} .

The work conjugates are the first Piola-Kirchhoff stress and the double stress,

.. math::

   P_{iJ} = \frac{\partial W}{\partial F_{iJ}}, \qquad Q_{iJK} = \frac{\partial W}{\partial G_{iJK}},

and the principle of virtual work reads

.. math::

   \int_{\Omega_0} \left( P_{iJ}\,\delta u_{i,J} + Q_{iJK}\,\delta u_{i,JK} \right) \mathrm{d}V_0
   = \int_{\Omega_0} b_i\,\delta u_i\,\mathrm{d}V_0
   + \int_{\partial\Omega_0} \left( t_i\,\delta u_i + r_i\,\frac{\partial\,\delta u_i}{\partial N} \right) \mathrm{d}A_0 ,

with the body force :math:`\boldsymbol b`, the traction :math:`\boldsymbol t` and the double traction
:math:`\boldsymbol r`, which works on the normal derivative of the displacement. Integration by parts gives the
equilibrium equation

.. math::

   \left( P_{iJ} - Q_{iJK,K} \right)_{,J} + b_i = 0 ,

a partial differential equation of fourth order in the displacement, and the boundary conditions: with the part of
:math:`\boldsymbol Q` that is symmetric in its last two indices, the normal :math:`\boldsymbol N` and the surface
gradient :math:`D_J = (\delta_{JK} - N_J N_K)\,\partial_K`,

.. math::

   t_i = \left( P_{iJ} - Q_{iJK,K} \right) N_J - D_J \left( Q_{iJK} N_K \right)
       + \left( D_L N_L \right) Q_{iJK} N_J N_K, \qquad
   r_i = Q_{iJK} N_J N_K .

Each point of the boundary thus has two conditions per displacement component:

- either the displacement or the traction :math:`\boldsymbol t` is prescribed, and
- either the normal derivative of the displacement or the double traction :math:`\boldsymbol r` is prescribed.

A free boundary is free of tractions and of double tractions; a *clamped* boundary prescribes the displacement and its
normal derivative. Where two smooth parts of the boundary meet in an edge, the double stress moreover is in
equilibrium with a line force :math:`Q_{iJK} N_K M_J`, summed over the two parts, :math:`\boldsymbol M` being the
tangent to the surface that is normal to the edge.

Material interface
^^^^^^^^^^^^^^^^^^

The materials implement ``Marmot::Materials::MaterialStrainGradientFiniteStrain``: ``computeStress`` receives
:math:`\boldsymbol F` and :math:`\boldsymbol G` and provides :math:`\boldsymbol P`, :math:`\boldsymbol Q`, the elastic
energy density and the four tangents :math:`\partial\boldsymbol P/\partial\boldsymbol F`,
:math:`\partial\boldsymbol P/\partial\boldsymbol G`, :math:`\partial\boldsymbol Q/\partial\boldsymbol F` and
:math:`\partial\boldsymbol Q/\partial\boldsymbol G`. The interface is three-dimensional (a plane strain state is the
3D state with :math:`F_{33} = 1`) and carries state variables, such that it is not restricted to elasticity. The
materials register with the ``Marmot::Registry::MaterialStrainGradientFiniteStrainFactory``:

.. list-table::
   :header-rows: 1

   * - Name
     - Model
     - Properties
   * - ``STRAINGRADIENTLINEARELASTIC``
     - :doc:`straingradientlinearelastic`: geometrically linear, isotropic, a single internal length (the gradient
       elasticity of Aifantis, a special case of Mindlin's form II)
     - :math:`E`, :math:`\nu`, :math:`l` [, :math:`\rho`]
   * - ``STRAINGRADIENTHYPERELASTICITY``
     - :doc:`straingradienthyperelasticity`: compressible neo-Hooke model with a quadratic potential of the gradient
       of the Green-Lagrange strain; objective, reduces to the linear model for small displacement gradients
     - :math:`K`, :math:`G`, :math:`l` [, :math:`\rho`]
   * - ``STRAINGRADIENTVONMISES``
     - :doc:`straingradientvonmises`: geometrically linear von Mises plasticity with isotropic hardening or softening
       and the elastic double stress of the linear model; the internal length sets the width of the localization
       zone (see :ref:`straingradientlocalization`)
     - :math:`E`, :math:`\nu`, :math:`f_\mathrm{y}^0`, :math:`H_\mathrm{lin}`, :math:`\Delta f_\mathrm{y}`,
       :math:`\delta`, :math:`l` [, :math:`\rho`]
   * - ``STRAINGRADIENTFINITESTRAINVONMISES``
     - :doc:`straingradientfinitestrainvonmises`: the finite strain counterpart, multiplicative plasticity with the
       Hencky law and the exponential map, and the second gradient part of the hyperelastic model (see
       :ref:`straingradientfinitestrainlocalization`)
     - as ``STRAINGRADIENTVONMISES``
   * - ``STRAINGRADIENTVONMISESDAMAGE``
     - :doc:`straingradientvonmisesdamage`: geometrically linear, ideal von Mises plasticity with isotropic damage
       that grows with the equivalent plastic strain; the double stress is elastic (default) or damaged like the
       stress (see :ref:`straingradientdamagelocalization`)
     - :math:`E`, :math:`\nu`, :math:`f_\mathrm{y}`, :math:`\varepsilon_\mathrm{f}`, :math:`l`
       [, :math:`\beta` [, :math:`\rho`]]

:math:`C^1`-continuous solution spaces
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The weak form contains the second gradients of the displacement and of the test function: the solution space must be
:math:`C^1`-continuous, which the :math:`C^0`-continuous Lagrangian finite elements and cells are not. Both meshfree
methods provide such spaces naturally:

- **MPM**: the B-splines of degree :math:`p \ge 2` of a background grid with simple knots are
  :math:`C^{p-1}`-continuous. The :doc:`straingradientcell` is registered for :math:`p = 2` and :math:`p = 3`, in 2D
  (plane strain) and 3D.
- **RKPM**: the shape functions of the reproducing kernel approximation inherit the continuity of the kernel
  functions; the quadratic and the cubic B-spline kernel are :math:`C^1`- and :math:`C^2`-continuous. The basis should
  be at least quadratic, such that constant strain gradients are reproduced. The :doc:`straingradientparticle` is a
  point particle (direct nodal integration) for plane strain and 3D.

Both hosts hand the displacement increment and its first and second gradients over to the
:doc:`straingradientmaterialpoint`, which accumulates :math:`\boldsymbol F` and :math:`\boldsymbol G` and returns
generalized stresses conjugate to the gradients of the increment. The residual is then linear in the gradients of the
test functions: the tangent has no geometric part, and it is exact.

Total and updated Lagrangian solutions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The shape functions are evaluated in the *intermediate* configuration, the last accepted state, and the dofs are the
displacement increments from it. As long as a host does not accept a state, the intermediate configuration is the
undeformed one, and the solution is a total Lagrangian one. Once an increment is accepted, the material moves: the
material points of the MPM move through the background grid and are assigned to the cells anew, the particles of the
RKPM move together with their kernel functions. The measures :math:`\boldsymbol F` and :math:`\boldsymbol G` are
updated with the chain rule (see :doc:`straingradientmaterialpoint`), such that the response always refers to the
undeformed configuration, for both ways of solving.

Benchmarks
----------

The formulation is verified with boundary value problems that have analytical solutions and exhibit size effects
(``TestStrainGradientBenchmarks`` in ``modules/cells/StrainGradientCell/test/benchmarks.cpp``). The test is its own
quasi-static host: it assembles the kernels of the particles and of the cells, imposes the essential boundary
conditions as linear constraints on the dofs and solves with Newton's method. All problems are plane strain problems
on a rectangular block, with :math:`E = 1000` and :math:`\nu = 0.3` unless noted otherwise, and are solved with three
discretizations on the same background cells:

- **RKPM**: ``StrainGradient/PlaneStrain/Point`` particles at the :math:`3 \times 3` Gauss points of the background
  cells, cubic B-spline kernels at the vertices of the cells with a support of 2.3 node spacings, and a quadratic
  basis;
- **MPM, p = 2** and **MPM, p = 3**: ``StrainGradient/BSpline/2`` and ``StrainGradient/BSpline/3`` cells with
  ``StrainGradient/PlaneStrain`` material points at the :math:`(p+1) \times (p+1)` Gauss points of the cells.

Two one-dimensional problems are embedded in the block, a strip of the length :math:`L`: the *bar*, in which the
displacement :math:`u(s)` along the strip depends on the coordinate :math:`s` along the strip and the lateral
displacement is suppressed (uniaxial strain, modulus :math:`C = \lambda + 2\mu`), and the *shear layer*, in which the
displacement is transverse to :math:`s` (modulus :math:`C = \mu`). They exercise different components of the double
stress. For the linear model, the energy per unit cross section and the equilibrium equation of both are

.. math::

   \Pi = \int_0^L \tfrac12\,C \left( u'^2 + l^2 u''^2 \right) \mathrm{d}s, \qquad
   C \left( u'' - l^2 u'''' \right) + b = 0 .

Small strains
^^^^^^^^^^^^^

**Sinusoidal body force.** The strip is held at both ends (:math:`u = 0`, free of double tractions) and loaded by
:math:`b = b_0 \sin(\pi s/L)`. The solution

.. math::

   u = \frac{b_0}{C\,k^2 \left( 1 + l^2 k^2 \right)} \sin(k s), \qquad k = \frac{\pi}{L},

is stiffer than the classical one by the factor :math:`1 + (\pi l/L)^2`. The table lists this factor as obtained
from the displacement at the middle of the strip, with 16 background cells along :math:`L`:

.. list-table::
   :header-rows: 1

   * - Problem
     - :math:`l/L`
     - analytical
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - bar
     - 0
     - 1.00000
     - 1.00030
     - 1.00001
     - 1.00000
   * - bar
     - 0.1
     - 1.09870
     - 1.09927
     - 1.09902
     - 1.09869
   * - bar
     - 0.2
     - 1.39478
     - 1.39655
     - 1.39607
     - 1.39478
   * - bar
     - 0.5
     - 3.46740
     - 3.47859
     - 3.47537
     - 3.46740
   * - shear layer
     - 0.2
     - 1.39478
     - 1.39655
     - 1.39607
     - 1.39478

The test requires the largest error of the displacement along the strip to be below :math:`5 \cdot 10^{-3}`
(quadratic spaces) and :math:`10^{-5}` (cubic B-splines) of the amplitude, and to fall by more than a factor of three
when the cells are halved: from 8 to 16 cells it falls by a factor of about 4 to 8 for the quadratic spaces, and by
16 for the cubic B-splines.

**Boundary layer at a clamped end.** The strip is clamped at :math:`s = 0` (:math:`u = 0` and :math:`u' = 0`) and
loaded by the traction :math:`t` at :math:`s = L`, which is free of double tractions (:math:`u'' = 0`). The classical
continuum is strained homogeneously by :math:`t/C`; the clamped end suppresses the strain in a boundary layer of the
width :math:`l`,

.. math::

   u' = \frac{t}{C} \left( 1 - \frac{\cosh\left( (L - s)/l \right)}{\cosh\left( L/l \right)} \right), \qquad
   u(L) = \frac{t L}{C} \left( 1 - \frac{l}{L} \tanh\frac{L}{l} \right) .

The shorter the strip is, relative to :math:`l`, the stiffer it is. The table lists the displacement of the loaded end
relative to that of the classical continuum, :math:`u(L)\,C/(t L)`, with 16 background cells along :math:`L`:

.. list-table::
   :header-rows: 1

   * - Problem
     - :math:`l/L`
     - analytical
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - bar
     - 0.2
     - 0.80002
     - 0.79849
     - 0.79921
     - 0.80002
   * - bar
     - 0.5
     - 0.51799
     - 0.51756
     - 0.51763
     - 0.51799
   * - bar
     - 1.0
     - 0.23841
     - 0.23821
     - 0.23821
     - 0.23841
   * - shear layer
     - 0.2
     - 0.80002
     - 0.79849
     - 0.79921
     - 0.80002

The strain is verified along the whole strip: its largest error is at most 2.4 % (RKPM), 1 % (quadratic B-splines)
and 0.03 % (cubic B-splines) of :math:`t/C`, and falls by a factor of more than 3 (more than 7 for the cubic
B-splines) from 8 to 16 cells.

**Pure bending.** A beam of the depth :math:`H` (:math:`\nu = 0`) with the curvature :math:`\kappa`,
:math:`u_x = -\kappa\,x\,(y - H/2)`, :math:`u_y = \tfrac12 \kappa\,x^2`, has the stress
:math:`\sigma_{xx} = -E \kappa\,(y - H/2)` and the constant double stress :math:`Q_{xxy} = -l^2 E \kappa`, which is in
equilibrium with a couple of line forces at the two edges of the end of the beam. The bending moment is

.. math::

   M = E \left( I + A\,l^2 \right) \kappa = E I \left( 1 + 12\,\frac{l^2}{H^2} \right) \kappa :

the bending stiffness increases as the depth of the beam approaches the internal length, the classical size effect of
thin beams. The table lists the bending stiffness relative to the classical one, from the deflection of a beam under
the moment :math:`M` (:math:`4 \times 2` background cells):

.. list-table::
   :header-rows: 1

   * - :math:`H/l`
     - analytical
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - :math:`\infty`
     - 1.00000
     - 1.00002
     - 1.00000
     - 1.00000
   * - 20
     - 1.03000
     - 1.03002
     - 1.03000
     - 1.03000
   * - 10
     - 1.12000
     - 1.12002
     - 1.12000
     - 1.12000
   * - 5
     - 1.48000
     - 1.48002
     - 1.48000
     - 1.48000
   * - 2
     - 4.00000
     - 4.00000
     - 4.00000
     - 4.00000
   * - 1
     - 13.00000
     - 12.99996
     - 13.00000
     - 13.00000

The solution is quadratic and thus contained in all three solution spaces. The B-spline grids, whose stiffness is
integrated exactly, reproduce the displacement field to round-off (:math:`10^{-13}`); the error of the RKPM, below
:math:`5 \cdot 10^{-4}` of the deflection, is that of the quadrature of its rational shape functions.

Finite strains
^^^^^^^^^^^^^^

With :doc:`straingradienthyperelasticity`, the energy of the two one-dimensional problems per unit cross section is,
in terms of the strain :math:`g = u'` (the stretch of the bar is :math:`s = 1 + g`, the amount of shear of the layer
is :math:`g`),

.. math::

   \Pi = \int_0^L \left( w(g) + \tfrac12\,a(g)\,g'^2 \right) \mathrm{d}s, \qquad
   \begin{aligned}
   \text{bar:} \quad & w = \tfrac{G}{2} \left( s^{4/3} + 2 s^{-2/3} - 3 \right) + \tfrac{K}{8} \left( s - s^{-1} \right)^2,
     & a &= l^2 (\lambda + 2\mu)\,s^2, \\
   \text{shear layer:} \quad & w = \tfrac{G}{2}\,g^2, & a &= l^2 \left( \mu + (\lambda + 2\mu)\,g^2 \right) .
   \end{aligned}

The strain gradient stiffness :math:`a` depends on the strain, and with it the width of a boundary layer. For the
boundary layer at a clamped end under the dead load :math:`t` (per unit undeformed cross section), the Euler-Lagrange
equation

.. math::

   a\,g'' = \frac{\mathrm{d}w}{\mathrm{d}g} - t - \frac12 \frac{\mathrm{d}a}{\mathrm{d}g}\,g'^2, \qquad
   g(0) = 0, \quad g'(L) = 0,

is solved by shooting with the classical Runge-Kutta method. This reference solution is itself verified, by its first
integral :math:`\tfrac12 a\,g'^2 - w + t\,g = \mathrm{const}` and, for a small load, by the analytical solution of the
linear problem.

The load :math:`t` is the one that strains the classical continuum homogeneously by :math:`g_c`. The table lists the
displacement of the loaded end relative to that of the classical continuum, :math:`u(L)/(g_c L)`, for the load
applied at once in a total Lagrangian solution with 16 background cells along :math:`L`. The column "small strains"
is the prediction :math:`1 - (l/L) \tanh(L/l)` of the linear model:

.. list-table::
   :header-rows: 1

   * - Problem
     - :math:`g_c`
     - :math:`l/L`
     - small strains
     - reference
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - bar, tension
     - 0.5
     - 0.2
     - 0.80002
     - 0.63882
     - 0.63724
     - 0.63784
     - 0.63882
   * - bar, tension
     - 0.5
     - 0.5
     - 0.51799
     - 0.32346
     - 0.32306
     - 0.32310
     - 0.32346
   * - bar, tension
     - 0.5
     - 1.0
     - 0.23841
     - 0.13849
     - 0.13835
     - 0.13835
     - 0.13849
   * - bar, compression
     - -0.3
     - 0.2
     - 0.80002
     - 0.89036
     - 0.88857
     - 0.88959
     - 0.89036
   * - shear layer
     - 1.0
     - 0.2
     - 0.80002
     - 0.71931
     - 0.71637
     - 0.71756
     - 0.71931

The size effect depends on the strain: it is stronger in tension and in shear and weaker in compression than the
linear model predicts, as the strain gradient stiffness :math:`a` grows with the stretch and with the amount of shear.
The test also verifies the elastic energy and the strain along the strip against the reference solution (the largest
error of the strain is below 4 % of :math:`g_c` for the quadratic spaces and below 0.05 % for the cubic B-splines), and
that Newton's method converges in at most seven iterations with the load applied at once.

**Updated Lagrangian solution.** The bar in tension (:math:`g_c = 0.2`, :math:`l/L = 0.2`, 16 background cells) is
loaded in three steps, each of which is accepted. The material points of the MPM then move through the grid, which
extends beyond the bar, and no longer are the Gauss points of its cells; the particles and the kernel functions of the
RKPM (here with a support of three node spacings, as the supports do not stretch with the material) move with the
material, and the dead load acts on the moving end of the bar:

.. list-table::
   :header-rows: 1

   * - reference
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 0.73303
     - 0.73291
     - 0.73334
     - 0.73304

The end displacement and the elastic energy agree with the reference solution within 1 % for the quadratic spaces
and within :math:`10^{-4}` for the cubic B-splines, which the test requires.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::MaterialStrainGradientFiniteStrain
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Registry::MaterialStrainGradientFiniteStrainFactory
   :allow-dot-graphs:
