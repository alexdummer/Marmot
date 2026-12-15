.. _straingradientfinitestrainvonmises:

Strain gradient von Mises plasticity at finite strains
======================================================

Theory
------

The model is the finite strain counterpart of :doc:`straingradientvonmises`: von Mises plasticity with isotropic
hardening or softening in a strain gradient continuum with a single internal length :math:`l`, with the same material
properties. Its first gradient part is the classical model of multiplicative plasticity with a logarithmic (Hencky)
elastic law and the exponential map of the flow rule (Simo, 1992), its second gradient part the one of
:doc:`straingradienthyperelasticity`.

With the multiplicative split :math:`\boldsymbol F = \boldsymbol F^\mathrm{e}\boldsymbol F^\mathrm{p}`, the elastic
left Cauchy-Green tensor :math:`\boldsymbol b^\mathrm{e} = \boldsymbol F\,\boldsymbol C^{\mathrm p\,-1}\boldsymbol F^T`,
:math:`\boldsymbol C^\mathrm{p} = \boldsymbol F^{\mathrm p\,T}\boldsymbol F^\mathrm{p}`, the logarithmic elastic strain
:math:`\boldsymbol\varepsilon^\mathrm{e} = \tfrac12\ln\boldsymbol b^\mathrm{e}` and the gradient
:math:`\mathcal E_{IJK} = E_{IJ,K}` of the Green-Lagrange strain, the free energy density per unit undeformed volume is

.. math::

   \psi = \tfrac12\,\varepsilon^\mathrm{e}_{ij}\,C_{ijkl}\,\varepsilon^\mathrm{e}_{kl}
        + \tfrac12\,l^2\,\mathcal E_{IJM}\,C_{IJKL}\,\mathcal E_{KLM},

with the isotropic elasticity tensor :math:`\mathbb C` of :math:`E` and :math:`\nu`. The Kirchhoff stress is
:math:`\boldsymbol\tau = \mathbb C : \boldsymbol\varepsilon^\mathrm{e}`. The yield function, the flow rule and the
yield stress are those of the classical von Mises model, in the Kirchhoff stress:

.. math::

   f = \| \operatorname{dev}\boldsymbol\tau \| - \sqrt{\tfrac23}\,f_\mathrm{y}(\kappa), \qquad
   -\tfrac12\,\mathcal L_v\boldsymbol b^\mathrm{e}\cdot\boldsymbol b^{\mathrm e\,-1}
     = \dot\lambda\,\frac{\operatorname{dev}\boldsymbol\tau}{\| \operatorname{dev}\boldsymbol\tau \|}, \qquad
   \dot\kappa = \sqrt{\tfrac23}\,\dot\lambda,

.. math::

   f_\mathrm{y}(\kappa) = \max\left( f_\mathrm{y}^0 + H_\mathrm{lin}\,\kappa
     + \Delta f_\mathrm{y} \left( 1 - \mathrm{e}^{-\delta\kappa} \right),\ 0 \right).

The flow is isochoric. Integrated with the exponential map, the update of the logarithmic elastic strain is the radial
return of the small strain model, applied to the trial strain
:math:`\boldsymbol\varepsilon^\mathrm{e,tr} = \tfrac12\ln(\boldsymbol F\,\boldsymbol C^{\mathrm p\,-1}_n\boldsymbol F^T)`:
the stress update is the return mapping of :doc:`vonmises`, the very one of :doc:`straingradientvonmises`, in the
logarithmic strains of the current configuration. The second gradient part is an elastic double stress of the gradient
of the total Green-Lagrange strain, the counterpart of the one of :doc:`straingradientvonmises`. The stress and the
double stress of the interface are

.. math::

   P_{iJ} = \tau_{ij}\,F^{-1}_{Jj} + \Xi_{JMK}\,G_{iMK}, \qquad Q_{iJK} = F_{iI}\,\Xi_{IJK}, \qquad
   \Xi_{IJK} = l^2\,C_{IJMN}\,\mathcal E_{MNK}.

Properties of the model
^^^^^^^^^^^^^^^^^^^^^^^

- For small strains the model is :doc:`straingradientvonmises`; for :math:`l = 0` it is the classical model of
  multiplicative von Mises plasticity with the Hencky law; below the yield stress it is a strain gradient
  hyperelasticity with the Hencky law in place of the neo-Hooke law of :doc:`straingradienthyperelasticity`.
- Along a path with fixed principal axes, the exponential map is exact: the model is the small strain model in the
  logarithmic strains, at any strain.
- Both parts are objective, and the model depends on the total deformation and on the plastic state at the beginning
  of the increment only.
- The algorithmic tangent of the first gradient part follows from the tangent of the return mapping,
  :math:`\partial\boldsymbol\tau/\partial\boldsymbol\varepsilon^\mathrm{e,tr}`, and the derivative of the logarithm
  of :math:`\boldsymbol b^\mathrm{e,tr}` by its spectral decomposition (``Marmot::Math::spectralDerivative``); the
  tangents of the second gradient part are those of :doc:`straingradienthyperelasticity`. With the associated flow,
  the exponential map and the isotropy, an incremental potential exists, and the tangent is symmetric.
- The strain gradient stiffness grows with the strain, since the second gradient part is a potential of the gradient
  of the Green-Lagrange strain: in simple shear by the amount :math:`\gamma`, the stiffness of
  :math:`\gamma_{,y}^2` is :math:`l^2 ( G + ( \lambda + 2G )\,\gamma^2 )`. At large strains, the localization zone of
  the softening model is therefore wider than that of :doc:`straingradientvonmises` (see the comparison below).
- The softening is bounded by :math:`\mathrm{d}f_\mathrm{y}/\mathrm{d}\kappa > -3G`, as for the small strain model.

Material properties
-------------------

The material is registered as ``STRAINGRADIENTFINITESTRAINVONMISES``, with the properties of
:doc:`straingradientvonmises`.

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
     - :math:`H_\mathrm{lin}`
     - Linear hardening modulus (softening if negative)
   * - 4
     - :math:`\Delta f_\mathrm{y}`
     - Change of the yield stress by the exponential term (softening if negative)
   * - 5
     - :math:`\delta`
     - Rate of the exponential term (:math:`\ge 0`)
   * - 6
     - :math:`l`
     - Internal length (:math:`\ge 0`)
   * - 7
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
     - 6
     - Logarithmic plastic strain :math:`\tfrac12\ln\boldsymbol C^\mathrm{p}` of the reference configuration in Voigt
       notation (xx, yy, zz, xy, xz, yz) with engineering shear strains; zero in the initial state, and the plastic
       strain of :doc:`straingradientvonmises` for small strains
   * - ``kappa``
     - 1
     - Equivalent plastic strain :math:`\kappa`

The state is relative to the reference configuration: the model is meant for total Lagrangian hosts, which pass the
deformation gradient from the reference configuration (as the localization benchmarks do), not for hosts that update
the configuration in every step.

Verification
------------

``TestStrainGradientFiniteStrainVonMises`` checks

- along a path with fixed principal axes into large plastic strains (:math:`\kappa > 0.08`), with tension, compression
  and unloading: the Kirchhoff stress, the equivalent plastic strain, the plastic strain and the energies are those of
  :doc:`vonmises` in the logarithmic strains, to round-off;
- for strains of the order of the yield strain :math:`10^{-6}`: the stress, the double stress, the state and the
  tangents are those of :doc:`straingradientvonmises`;
- the four tangents against numerical differentiation, for an elastic step and for plastic steps at strains up to
  0.2 that start from a plastic state, and their symmetry;
- objectivity: a superposed rotation rotates the stress and the double stress and leaves the energies and the state
  unchanged;
- the second gradient part against :doc:`straingradienthyperelasticity`, and the isochoric flow
  (:math:`\operatorname{tr}\ln\boldsymbol C^\mathrm{p} = 0`);
- the state update, elastic unloading, a negative volume, the factory and the validation of the properties.

In the benchmarks of :doc:`straingradientelasticity`, the model in its elastic range solves the boundary layers at a
clamped end at finite strain (a bar stretched by 50 % and compressed by 30 %, a shear layer sheared by 100 %) with the
accuracy of :doc:`straingradienthyperelasticity`: the reference solutions are those of the one-dimensional problems
with the energies of the Hencky law, :math:`w = \tfrac12(\lambda + 2\mu)\ln^2(1 + g)` for the bar and
:math:`w = 2\mu\,\mathrm{asinh}^2(\gamma/2)` for the shear layer. (The updated Lagrangian variant of the benchmark
does not apply to a model with a plastic state in the reference configuration.)

.. _straingradientfinitestrainlocalization:

Comparison with the small strain model in the localization benchmarks
---------------------------------------------------------------------

The localization benchmarks of :doc:`straingradientvonmises` (see :ref:`straingradientlocalization`) are solved with
both models, with the same properties, discretizations and load steps (``TestStrainGradientLocalization``). The
problems are at small strains: the yield strain is :math:`\tau_\mathrm{y}/G = 0.0025`, and the equivalent plastic
strain reaches 0.014 at the end of the loading. To compare the models at larger strains, the study also solves them
with the strain scale :math:`s`: the moduli :math:`E/s` and :math:`H_\mathrm{lin}/s` give the same stresses at
:math:`s` times the strains. The solution of the small strain model does not depend on :math:`s`, apart from the
scaling of the strains and the displacements (the study reproduces it to all digits); the one of the finite strain model
does.

**At the strain level of the problems** (:math:`s = 1`) the models agree on all discretizations, as fine as 160 cells.
In the shear layer the displacement and the dissipation at :math:`0.6\,\tau_\mathrm{y}` differ by 0.03 % to 0.05 % for
:math:`l = 0.02\,H`, and not at all for :math:`l = 0`. In the tension test, the displacement differs by 0.1 % to 0.2 %
and the dissipation by about :math:`-0.3\,\%`, for :math:`l = 0.015\,B` and for :math:`l = 0`. The tables of
:ref:`straingradientlocalization` therefore hold for both models. The finite strain model needs about one Newton
iteration more per load step, since it is nonlinear in its elastic range as well.

**At larger strains** the localization zone of the finite strain model widens. The state beyond the peak, divided by
the strain scale, with :math:`l = 0.02\,H` in the shear layer (MPM, p = 3, 80 cells) and :math:`l = 0.015\,B` in the
tension test (MPM, p = 3, :math:`16 \times 32` cells):

.. list-table::
   :header-rows: 2

   * -
     - shear layer, :math:`\bar\tau = 0.6\,\tau_\mathrm{y}`
     -
     -
     - tension test, :math:`0.75\,\sigma_\mathrm{y}`
     -
     -
     -
   * - model, :math:`s`
     - :math:`10^3\,\Delta/s`
     - :math:`10^3\,D/s`
     - :math:`w_\mathrm{p}/H`
     - peak / :math:`\sigma_\mathrm{y}`
     - :math:`10^3\,\Delta/s`
     - :math:`10^3\,D/s`
     - :math:`V_\mathrm{p}/B^2`
   * - small strains
     - 5.203
     - 2.536
     - 0.242
     - 0.996
     - 4.046
     - 2.085
     - 0.249
   * - finite strains, 1
     - 5.205
     - 2.537
     - 0.242
     - 0.995
     - 4.049
     - 2.079
     - 0.249
   * - finite strains, 4
     - 5.228
     - 2.553
     - 0.244
     - 0.989
     - 4.062
     - 2.062
     - 0.249
   * - finite strains, 16
     - 5.579
     - 2.787
     - 0.269
     - 0.968
     - 4.142
     - 2.031
     - 0.262
   * - finite strains, 64
     - 9.206
     - 5.226
     - 0.525
     - 0.888
     - 4.378
     - 1.702
     - 0.479

With :math:`s = 16` the shear strain in the zone reaches about 0.4, with :math:`s = 64` about 1.6. The main effect is
the strain gradient stiffness, which grows with the strain (see the properties above): in the shear layer it is
:math:`l^2 (G + 3G\gamma^2)` for :math:`\nu = 0.25`. With :math:`s = 64` the participating width more than doubles, and
with it the displacement and the dissipation. The solution remains independent of the discretization: RKPM and MPM
with p = 3 on 40 and 80 cells agree within 0.2 %. In the tension test, the reduction of the cross section adds a
geometric softening. The peak of the nominal load drops to :math:`0.89\,\sigma_\mathrm{y}`, part of the drop beyond
it is geometric, and the dissipation at the comparison load decreases, although the band widens.

The large strains make the path harder to follow. With :math:`s = 64`, Newton's method fails on the grids of 20 cells
before the comparison load, and on the quadratic grids of 40 and 80 cells beyond it (the latter results are listed).
On the cubic grid of :math:`32 \times 64` cells, the classical tension test with the finite strain model fails
beyond the peak, at :math:`0.89\,\sigma_\mathrm{y}`. This case is at the limit of the path following with both models.

The automated test runs the tests of :ref:`straingradientlocalization` with both models. For the finite strain model,
these are the shear layer against the analytical solution, the classical shear layer, and the shear band of the
tension test. The study, which the test executable runs when it is called with a directory, writes the runs of the
finite strain model with the prefix ``finite_`` and those at larger strains with the prefix ``scale_<s>_small_`` or
``scale_<s>_finite_``.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::StrainGradientFiniteStrainVonMises
   :allow-dot-graphs:
