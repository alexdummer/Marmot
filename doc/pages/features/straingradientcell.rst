Strain Gradient Cell
====================

Theory
------

The strain gradient cell is the MPM background cell of the strain gradient formulation
(:doc:`straingradientelasticity`). It carries the displacement field (``nDim`` dofs per node) and assembles the
residual and the tangent of the :doc:`straingradientmaterialpoint` instances it currently hosts. The cell geometries,
the cell interface and the MPM workflow are described in :doc:`meshfreecells`; the RKPM counterpart of this
formulation is the :doc:`straingradientparticle`.

The weak form of a strain gradient continuum contains the second gradients of the displacement and of the test
function, and requires a :math:`C^1`-continuous solution space. The cell is therefore a B-spline cell (one knot span of
a B-spline background grid) of degree :math:`p \ge 2`: with simple interior knots, the B-splines are
:math:`C^{p-1}`-continuous across the cell boundaries. Lagrangian cells, which are only :math:`C^0`-continuous, are not
provided for this formulation.

As usual in MPM, the grid dofs :math:`\Delta q_{Bk}` are the **increments** of the current step, and the material
points carry the accumulated state. The cell nodes define the intermediate configuration :math:`\boldsymbol{Y}` (the
configuration at the beginning of the increment). When the material points are assigned, the cell evaluates at the
position :math:`\boldsymbol{Y}_p` of each material point the shape functions :math:`N_A`, their gradients
:math:`\partial N_A/\partial Y_M` and their second gradients :math:`\partial^2 N_A/\partial Y_M \partial Y_N`
(``BSplineCellGeometry::d2NdX2``), and caches them. Each material point then receives

.. math::

   \Delta u_i = N_B\,\Delta q_{Bi}, \qquad
   \frac{\partial \Delta u_i}{\partial Y_M} = \frac{\partial N_B}{\partial Y_M}\,\Delta q_{Bi}, \qquad
   \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N}
     = \frac{\partial^2 N_B}{\partial Y_M \partial Y_N}\,\Delta q_{Bi},

and returns the generalized stress :math:`\tilde{\boldsymbol{s}}_i` conjugate to the first and second gradients
:math:`\boldsymbol{\gamma}_i` of the increment, per unit undeformed volume, with its tangent (see
:doc:`straingradientmaterialpoint`). With the gradients of a node collected in
:math:`\boldsymbol{g}_A = [\partial N_A/\partial Y_M;\ \partial^2 N_A/\partial Y_M \partial Y_N]`, the residual and
its tangent are the sums over the material points with their undeformed volumes :math:`V_p^0`,

.. math::

   r_{Ai} = \sum_p \tilde{s}_{ia}\,g_{Aa}\,V_p^0 , \qquad
   \frac{\partial r_{Ai}}{\partial \Delta q_{Bk}}
     = \sum_p g_{Aa}\,\frac{\partial \tilde{s}_{ia}}{\partial \gamma_{kb}}\,g_{Bb}\,V_p^0 .

The tangent is exact; it has no geometric part, since the generalized stress is conjugate to the gradients with
respect to the (fixed) intermediate configuration. The cell does not contain an inertia term in the residual; it
provides the consistent mass matrix :math:`M_{AiBi} = \sum_p N_A\,N_B\,\rho_0\,V_p^0` and the lumped mass (its row
sums) to the host.

The knot vectors are given in physical coordinates, and the geometry map of the grid is the identity (see
:doc:`meshfreecells`), so the parametric derivatives of the B-splines are the gradients.

.. note::

   The natural boundary conditions of a strain gradient continuum comprise tractions *and* double tractions; a free
   boundary is free of both, which the weak form provides without further ado. Essential boundary conditions are
   imposed by the host on the grid dofs: the displacement and, at a clamped boundary, also its normal derivative,
   both of which are linear constraints on the control points whose B-splines do not vanish at the boundary.

Loads
-----

.. list-table::
   :header-rows: 1

   * - Name
     - Type
     - Contribution
   * - ``BODYFORCE``
     - body load
     - :math:`r_{Ai} \mathrel{-}= \sum_p N_A\,b_i\,V_p^0`, body force :math:`\boldsymbol{b}` per undeformed volume
       (no tangent)

Distributed loads are not provided (``computeDistributedLoad`` throws).

Mixed cell: volumetric locking
------------------------------

Under (nearly) isochoric deformation, e.g. in the plastic flow of von Mises plasticity
(:doc:`straingradientvonmises`, :doc:`straingradientgeneralizedvonmises`), the displacement cell **locks**: the
quadratic and cubic B-splines contain too few divergence-free fields, and the response is too stiff. At a notch root in
plane strain, for instance, the displacement cell gives a stress :math:`\sigma_{xx} \approx 1.7\,\sigma_\mathrm{Y}` at
the free surface instead of zero. Reduced integration is not an option in MPM, where the material points are the
quadrature points.

The mixed cell ``StrainGradient/BSpline/.../Mixed`` replaces the volumetric part of the displacement increment and of
its gradient by an independent volumetric strain increment :math:`\bar\theta`. The mean stress :math:`p`, a Lagrange
multiplier, ties :math:`\bar\theta` to the divergence :math:`\theta = \partial \Delta u_k/\partial Y_k` of the
displacement increment. Both are interpolated by the :math:`C^0` multilinear functions :math:`L_v` of the knot span,
with values at its :math:`2^{n_\mathrm{dim}}` vertices, so that :math:`\nabla\bar\theta` exists. The material points
receive

.. math::

   \frac{\partial \Delta u_i}{\partial Y_M} + \frac{\delta_{iM}}{n_\mathrm{dim}}\,(\bar\theta - \theta), \qquad
   \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N}
     + \frac{\delta_{iM}}{n_\mathrm{dim}}\,(\bar\theta_{,N} - \theta_{,N}),

i.e. the divergence of the increment is :math:`\bar\theta` and its gradient :math:`\nabla\bar\theta`, while the
deviatoric parts are those of the displacement: a B-bar method for the strain and for its gradient. In plane strain the
split acts in the plane, and the out-of-plane strain stays zero. The cell evaluates the stationarity conditions of

.. math::

   \sum_p V_p^0\, W(\bar{\boldsymbol\gamma}_p)
   + \sum_v p_v \Big( \sum_p V_p^0\, L_v\, \theta - M_v\, \bar\theta_v \Big), \qquad
   M_v = \sum_p V_p^0\, L_v ,

with the coupling of :math:`\bar\theta` and :math:`p` lumped to the vertices. Eliminating :math:`p` and
:math:`\bar\theta` from the assembled system gives :math:`\bar\theta_v = \sum_p V_p^0 L_v\, \theta / M_v`: the
volumetric strain projected to the vertices of the grid by the material points of all neighbouring cells. The cell
evaluates this global projection in the mixed form, from its own material points only. Displacement and volumetric
strain form an isogeometric Taylor--Hood pair. A projection to each cell (a constant :math:`\bar\theta` per knot
span) removes the locking of classical plasticity too, but with an internal length it produces checkerboard patterns
of the volumetric strain, whose gradient it cannot represent.

The tangent is exact and symmetric, but **indefinite** (the mean stress block is zero): the host needs a solver that
pivots. The volumetric strain and the mean stress have no mass, so the mixed cell is meant for implicit, quasi-static
analyses. At convergence, :math:`p_v` is the mean stress projected to vertex :math:`v`.

The vertex values are stored at the control points with the local indices 0 and 1 in each direction: control point
:math:`i` of the grid carries the values of vertex :math:`i`, consistently in all cells that share the vertex. The node
fields are ``displacement`` at all nodes, and ``mean stress`` and ``volumetric strain`` (one dof each) at the vertex
nodes. The cell's dofs are blocked by field, in this order (``getDofIndicesPermutationPattern`` maps the node-wise
order to it). Like the displacement increments, both vertex fields are values of the step, and the host may reset them
with the grid.

Registered cells
----------------

.. list-table::
   :header-rows: 1

   * - Name
     - Class
     - Dimension
     - Geometry
   * - ``StrainGradient/BSpline/2``, ``/3``
     - ``StrainGradientBSplineCell<2, 2|3>``
     - 2D, plane strain
     - B-spline of order 2, 3 (9, 16 nodes)
   * - ``StrainGradient/BSpline/3D/2``, ``/3``
     - ``StrainGradientBSplineCell<3, 2|3>``
     - 3D
     - B-spline of order 2, 3 (27, 64 nodes)
   * - ``StrainGradient/BSpline/2/Mixed``, ``/3/Mixed``
     - ``StrainGradientMixedBSplineCell<2, 2|3>``
     - 2D, plane strain
     - B-spline of order 2, 3 (9, 16 nodes; 4 vertex nodes)
   * - ``StrainGradient/BSpline/3D/2/Mixed``, ``/3/Mixed``
     - ``StrainGradientMixedBSplineCell<3, 2|3>``
     - 3D
     - B-spline of order 2, 3 (27, 64 nodes; 8 vertex nodes)

The node field of the displacement cells is ``displacement``; their dofs are ordered node by node. The cells have no
properties; the material is assigned to the material points.

Implementation
--------------

.. doxygenclass:: Marmot::Discretizations::Cells::StrainGradientBSplineCell
   :allow-dot-graphs:

.. doxygenclass:: Marmot::Discretizations::Cells::StrainGradientMixedBSplineCell
   :allow-dot-graphs:
