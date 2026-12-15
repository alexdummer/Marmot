.. _straingradientgeneralizedvonmises:

Strain gradient plasticity with a generalized von Mises yield condition
=======================================================================

Theory
------

In :doc:`straingradientvonmises` the double stress is elastic: the strain gradient stiffens the material, but only
the stress yields. In the model of Nazarenko, Chirkov & Altenbach (2026), in the spirit of Fleck & Hutchinson
(1997), the double stress takes part in the yield condition, and the strain gradient has a plastic part of its own.
The model is geometrically linear. With the infinitesimal strain :math:`\varepsilon_{ij} = \tfrac12 (H_{ij} +
H_{ji})`, :math:`\boldsymbol H = \boldsymbol F - \boldsymbol I`, and its gradient :math:`\eta_{ijk} =
\varepsilon_{ij,k} = \tfrac12 (G_{ijk} + G_{jik})`, the deviatoric parts

.. math::

   e_{ij} = \varepsilon_{ij} - \tfrac13 \varepsilon_{mm}\delta_{ij}, \qquad
   \eta^\mathrm{D}_{ijk} = \eta_{ijk} - \tfrac13 \eta_{mmk}\delta_{ij}

split additively into elastic and plastic parts, :math:`e_{ij} - e^\mathrm{p}_{ij}` and :math:`\eta^\mathrm{D}_{ijk} -
\eta^\mathrm{p}_{ijk}`. The volumetric parts are elastic. The free energy density is that of
:doc:`straingradientlinearelastic` in the elastic parts, with the bulk modulus :math:`K`, the shear modulus
:math:`G` and the *energetic* length :math:`l_\mathrm{e}`:

.. math::

   \psi = \tfrac{K}{2}\varepsilon_{mm}^2 + G\,(e_{ij} - e^\mathrm{p}_{ij})(e_{ij} - e^\mathrm{p}_{ij})
        + l_\mathrm{e}^2 \left( \tfrac{K}{2}\eta_{mmk}\eta_{nnk}
        + G\,(\eta^\mathrm{D}_{ijk} - \eta^\mathrm{p}_{ijk})(\eta^\mathrm{D}_{ijk} - \eta^\mathrm{p}_{ijk}) \right).

The stress and the double stress are therefore

.. math::

   \sigma_{ij} = K\varepsilon_{mm}\delta_{ij} + s_{ij}, \quad s_{ij} = 2G\,(e_{ij} - e^\mathrm{p}_{ij}), \qquad
   \mu_{ijk} = l_\mathrm{e}^2 K\eta_{mmk}\delta_{ij} + m_{ijk}, \quad
   m_{ijk} = 2G\,l_\mathrm{e}^2\,(\eta^\mathrm{D}_{ijk} - \eta^\mathrm{p}_{ijk}).

The deviatoric stress and the deviatoric double stress yield together. The yield function, with the *dissipative*
length :math:`l_\mathrm{p}` and the generalized equivalent plastic strain :math:`q`, is

.. math::

   f = S - f_\mathrm{y}(q), \qquad
   S = \sqrt{\tfrac32 \left( s_{ij}s_{ij} + \frac{m_{ijk}m_{ijk}}{l_\mathrm{p}^2} \right)}, \qquad
   f_\mathrm{y}(q) = f_\mathrm{y}^0 + H q.

The flow is associated:

.. math::

   \Delta e^\mathrm{p}_{ij} = \frac32\,\Delta q\,\frac{s_{ij}}{S}, \qquad
   \Delta\eta^\mathrm{p}_{ijk} = \frac{3}{2 l_\mathrm{p}^2}\,\Delta q\,\frac{m_{ijk}}{S}, \qquad
   \Delta q = \sqrt{\tfrac23 \left( \Delta e^\mathrm{p}_{ij}\Delta e^\mathrm{p}_{ij}
     + l_\mathrm{p}^2\,\Delta\eta^\mathrm{p}_{ijk}\Delta\eta^\mathrm{p}_{ijk} \right)}.

The plastic strain gradient :math:`\boldsymbol\eta^\mathrm{p}` is an internal variable of the material point, not the
gradient of the plastic strain field. The model is therefore a local second gradient model: the double stress yields,
but no higher-order boundary conditions on the plastic strain are needed. Its limits are

- :math:`l_\mathrm{e} = 0`: classical von Mises plasticity (:doc:`vonmises`), without double stress;
- :math:`l_\mathrm{p} \to \infty`: the double stress does not enter the yield function and stays elastic, as in
  :doc:`straingradientvonmises` with :math:`l = l_\mathrm{e}`.

Return mapping
^^^^^^^^^^^^^^

In the generalized deviatoric strain :math:`\boldsymbol y = (\boldsymbol e, l_\mathrm{p}\boldsymbol\eta^\mathrm{D})`
and the generalized stress :math:`\boldsymbol x = (\boldsymbol s, \boldsymbol m / l_\mathrm{p})`, both with
:math:`9 + 27` components, the model is von Mises plasticity, :math:`S = \sqrt{3/2\,\boldsymbol x\cdot\boldsymbol x}`.
Its elasticity is :math:`\boldsymbol x = 2G\,\mathrm{diag}(1, r^2)(\boldsymbol y - \boldsymbol y^\mathrm{p})` with the
ratio of the lengths :math:`r = l_\mathrm{e}/l_\mathrm{p}`. The implicit (backward Euler) update scales the two parts
of the trial stress differently,

.. math::

   \boldsymbol s = \frac{\boldsymbol s^\mathrm{tr}}{1 + 3G\Delta q/S}, \qquad
   \boldsymbol m = \frac{\boldsymbol m^\mathrm{tr}}{1 + 3Gr^2\Delta q/S},

and :math:`\Delta q` solves the scalar equation :math:`S(\Delta q) = f_\mathrm{y}(q_n + \Delta q)`. The equation is
solved by a Newton method safeguarded by bisection. For :math:`r = 1` the update is the radial return
:math:`S = S^\mathrm{tr} - 3G\Delta q`. The consistent tangent of the generalized stress follows in closed form:

.. math::

   \frac{\partial\boldsymbol x}{\partial\boldsymbol y} = \boldsymbol\Xi
     - \frac{(\boldsymbol\Xi\boldsymbol n)(\boldsymbol\Xi\boldsymbol n)^\mathsf{T}}{H + \boldsymbol n^\mathsf{T}\boldsymbol\Xi\boldsymbol n},
   \qquad \boldsymbol n = \frac{3\boldsymbol x}{2S}, \qquad
   \boldsymbol\Xi = \left( \boldsymbol P - \frac{\Delta q}{S}\boldsymbol n\boldsymbol n^\mathsf{T} \right)^{-1},

with :math:`\boldsymbol P^{-1} = \mathrm{diag}\big( 2G/(1 + 3G\Delta q/S),\ 2Gr^2/(1 + 3Gr^2\Delta q/S) \big)`; the
inverse is that of Sherman and Morrison. The tangent is symmetric, and it couples all four blocks
:math:`\partial(\boldsymbol P, \boldsymbol Q)/\partial(\boldsymbol F, \boldsymbol G)` in the plastic range.

The paper integrates the flow rule with a secant update, which is exact for proportional loading. The backward Euler
update here is consistent for every loading path, including unloading.

Material properties
-------------------

The material is registered as ``STRAINGRADIENTGENERALIZEDVONMISES``.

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
     - :math:`f_\mathrm{y}^0`
     - Initial yield stress (:math:`> 0`)
   * - 3
     - :math:`H`
     - Linear hardening modulus (:math:`\ge 0`)
   * - 4
     - :math:`l_\mathrm{e}`
     - Energetic length (:math:`\ge 0`)
   * - 5
     - :math:`l_\mathrm{p}`
     - Dissipative length (:math:`> 0`)
   * - 6
     - :math:`\rho`
     - Density (optional)

State variables
---------------

.. list-table::
   :header-rows: 1
   :align: left

   * - **Name**
     - **Size**
     - **Description**
   * - ``plastic strain``
     - 9
     - Deviatoric plastic strain :math:`e^\mathrm{p}_{ij}`, row major
   * - ``plastic strain gradient``
     - 27
     - Plastic strain gradient :math:`\eta^\mathrm{p}_{ijk}` at index :math:`9i + 3j + k`
   * - ``q``
     - 1
     - Generalized equivalent plastic strain :math:`q`

The state variables are updated in place. A host restores the state of the beginning of the increment before it
evaluates the material again in the same increment.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::StrainGradientGeneralizedVonMises
   :allow-dot-graphs:
