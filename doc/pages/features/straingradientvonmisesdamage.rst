.. _straingradientvonmisesdamage:

Strain gradient von Mises plasticity with damage
================================================

Theory
------

The model combines ideal von Mises plasticity with isotropic damage in a strain gradient continuum with a single
internal length :math:`l`. The plastic flow is the one of the classical model :doc:`vonmises` without hardening, in
terms of the effective stress. The softening results from the damage only, which is driven by the equivalent plastic
strain. The second gradient part is the one of :doc:`straingradientlinearelastic`, with a double stress that is either
elastic, as in :doc:`straingradientvonmises`, or damaged like the stress. With the infinitesimal strain
:math:`\varepsilon_{ij} = \tfrac12 (H_{ij} + H_{ji})`, :math:`\boldsymbol H = \boldsymbol F - \boldsymbol I`, its
gradient :math:`\varepsilon_{ij,k} = \tfrac12 (G_{ijk} + G_{jik})`, the plastic strain
:math:`\boldsymbol\varepsilon^\mathrm{p}` and the damage :math:`\omega`, the free energy density is

.. math::

   \psi = (1 - \omega)\,\tilde\psi_\mathrm{e} + g(\omega)\,\tilde\psi_\mathrm{g}, \qquad
   \tilde\psi_\mathrm{e} = \tfrac12\,(\varepsilon_{ij} - \varepsilon^\mathrm{p}_{ij})\,C_{ijkl}\,(\varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl}), \qquad
   \tilde\psi_\mathrm{g} = \tfrac12\,l^2\,\varepsilon_{ij,m}\,C_{ijkl}\,\varepsilon_{kl,m},

with the isotropic elasticity tensor :math:`\mathbb C`. The stress and the double stress are

.. math::

   \sigma_{ij} = (1 - \omega)\,\tilde\sigma_{ij}, \qquad
   \tilde\sigma_{ij} = C_{ijkl}\,(\varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl}), \qquad
   Q_{ijk} = g(\omega)\,l^2\,C_{ijmn}\,\varepsilon_{mn,k} .

The interaction function :math:`g` couples the damage to the second gradient part. It decreases from :math:`g(0) = 1`
to :math:`g(1) = 1 - \beta` with the coupling :math:`0 \le \beta \le 1`: for :math:`\eta = 0` linearly,

.. math::

   g(\omega) = 1 - \beta\,\omega ,

and for :math:`\eta > 0` by the decreasing interactions of Poh and Sun (2017) with the residual interactions
:math:`R = 1 - \beta`,

.. math::

   g(\omega) = \frac{(1 - R)\,\mathrm{e}^{-\eta\,\omega} + R - \mathrm{e}^{-\eta}}{1 - \mathrm{e}^{-\eta}} ,

which tends to the linear function for :math:`\eta \to 0` and lets the interactions drop already at moderate damage
for large :math:`\eta`. For :math:`\beta = 0` the double stress is elastic for any :math:`\eta`, for
:math:`\beta = 1` it vanishes with complete damage. The default is :math:`\beta = 0`, see
:ref:`straingradientdamagechoice`. The yield function and the flow rule are those of the
classical model in terms of the effective stress :math:`\tilde{\boldsymbol\sigma}` with the deviator
:math:`\tilde{\boldsymbol s}`,

.. math::

   f = \| \tilde{\boldsymbol s} \| - \sqrt{\tfrac23}\,f_\mathrm{y}, \qquad
   \dot{\boldsymbol\varepsilon}^\mathrm{p} = \dot\lambda\,\frac{\tilde{\boldsymbol s}}{\| \tilde{\boldsymbol s} \|}, \qquad
   \dot\kappa = \sqrt{\tfrac23}\,\dot\lambda,

and the damage grows with the equivalent plastic strain :math:`\kappa`,

.. math::

   \omega = 1 - \exp\left( -\frac{\kappa}{\varepsilon_\mathrm{f}} \right) .

In plastic loading the von Mises stress is
:math:`(1 - \omega)\,f_\mathrm{y} = f_\mathrm{y}\,\mathrm{e}^{-\kappa/\varepsilon_\mathrm{f}}`: it softens with the
initial slope :math:`-f_\mathrm{y}/\varepsilon_\mathrm{f}` with respect to :math:`\kappa` and vanishes only in the
limit :math:`\kappa \to \infty`. The material unloads with the damaged stiffness :math:`(1 - \omega)\,\mathbb C`. The
dissipation is

.. math::

   \boldsymbol\sigma : \dot{\boldsymbol\varepsilon}^\mathrm{p} + Y\,\dot\omega
   = (1 - \omega)\,f_\mathrm{y}\,\dot\kappa + Y\,\dot\omega \ge 0, \qquad
   Y = -\frac{\partial\psi}{\partial\omega} = \tilde\psi_\mathrm{e} - g'(\omega)\,\tilde\psi_\mathrm{g} .

The damage is driven by the equivalent *plastic* strain: below the yield stress the material is elastic and undamaged,
and the damage is a function of the state variable of the plasticity model. An equivalent measure of the total strain
as the driving variable would be a different model, with damage that may also grow in the elastic range.

The localization zone and the two couplings
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In a softening classical continuum, the strain localizes in a zone whose width is set by the discretization (see
:doc:`straingradientvonmises`). Here, the second gradient term sets the width, and the coupling :math:`\beta` decides
how the zone develops. This is seen in a layer under the shear force :math:`\bar\tau` per unit area, with the shear
strain :math:`\gamma(y)`, for the linear interaction function (:math:`\eta = 0`), the yield stress :math:`\tau_\mathrm{y} = f_\mathrm{y}/\sqrt3` in shear and
:math:`\gamma_\mathrm{y} = \tau_\mathrm{y}/G`. In plastic loading the elastic strain is :math:`\gamma_\mathrm{y}`, and
the shear stress is

.. math::

   \tau = (1 - \omega)\,\tau_\mathrm{y} = \tau_\mathrm{y} \exp\left( -\frac{\gamma - \gamma_\mathrm{y}}{\gamma_\mathrm{f}} \right),
   \qquad \gamma_\mathrm{f} = \sqrt3\,\varepsilon_\mathrm{f} .

Equilibrium is

.. math::

   \tau - \left( (1 - \beta\,\omega)\,l^2\,G\,\gamma_{,y} \right)_{,y} = \bar\tau ,

and outside of the localization zone of the width :math:`w` around :math:`y_0`, the material unloads elastically,
:math:`\gamma = \bar\tau/G + (\gamma_\mathrm{y} - \bar\tau/G) \exp( -(|y - y_0| - w/2)/l )`. Let
:math:`r = \sqrt{\tau_\mathrm{y}/(G\,\gamma_\mathrm{f})}`: :math:`-r^2\,G` is the tangent modulus at the onset of
yielding.

- :math:`\beta = 1`, **damaged double stress.** In terms of the integrity :math:`u = 1 - \omega`, the strain is
  :math:`\gamma = \gamma_\mathrm{y} - \gamma_\mathrm{f} \ln u`, and the equilibrium equation is linear,

  .. math::

     l^2\,u_{,yy} + r^2 \left( u - \frac{\bar\tau}{\tau_\mathrm{y}} \right) = 0, \qquad
     u = \frac{\bar\tau}{\tau_\mathrm{y}} - \left( 1 - \frac{\bar\tau}{\tau_\mathrm{y}} \right) \sqrt{1 + r^2}\,
         \cos\frac{r\,(y - y_0)}{l} .

  The zone keeps the width

  .. math::

     w = \frac{2l}{r} \left( \pi - \arctan r \right)

  of the model with linear softening (:doc:`straingradientvonmises`). The integrity in the middle of the zone vanishes
  at the finite load :math:`\bar\tau = \tau_\mathrm{y} \sqrt{1 + r^2}/(1 + \sqrt{1 + r^2})`. There the strain is
  singular (logarithmically, the displacement remains continuous), and the solution cannot be continued: the layer
  fails. The displacement of the layer of the height :math:`H` is

  .. math::

     \Delta = \frac{H\,\bar\tau}{G} + \left( \gamma_\mathrm{y} - \frac{\bar\tau}{G} \right) \left( w + 2l \right)
              - \gamma_\mathrm{f} \int_{-w/2}^{w/2} \ln u\,\mathrm{d}y .

- :math:`\beta = 0`, **elastic double stress.** With :math:`x = \gamma - \gamma_\mathrm{y}`, the equilibrium equation
  :math:`l^2\,G\,x_{,yy} = \tau_\mathrm{y}\,\mathrm{e}^{-x/\gamma_\mathrm{f}} - \bar\tau` has the first integral

  .. math::

     \tfrac12\,l^2\,G\,x_{,y}^2 = \phi(x) = \tau_\mathrm{y}\,\gamma_\mathrm{f} \left( 1 - \mathrm{e}^{-x/\gamma_\mathrm{f}} \right)
       - \bar\tau\,x + \frac{(\tau_\mathrm{y} - \bar\tau)^2}{2G} .

  The strain :math:`x_0` in the middle of the zone is the root of :math:`\phi`, and the width and the displacement
  follow by quadrature,

  .. math::

     w = l \sqrt{2G} \int_0^{x_0} \frac{\mathrm{d}x}{\sqrt{\phi(x)}}, \qquad
     \Delta = \frac{H\,\bar\tau}{G} + 2l \left( \gamma_\mathrm{y} - \frac{\bar\tau}{G} \right)
              + l \sqrt{2G} \int_0^{x_0} \frac{\gamma_\mathrm{y} + x - \bar\tau/G}{\sqrt{\phi(x)}}\,\mathrm{d}x .

  At the peak of the load the zone has the width of the other coupling. It widens as the load decreases, and the
  load does not vanish at a finite strain: the undamaged double stress keeps transferring it.

Both solutions hold while the zone is far from the ends of the layer. The model is verified against them with RKPM and
MPM, see :ref:`straingradientdamagelocalization`.

.. _straingradientdamagechoice:

Choice of the coupling
^^^^^^^^^^^^^^^^^^^^^^

The elastic double stress (:math:`\beta = 0`) is the default. It keeps the regularization by the internal length up to
complete damage: the strain remains bounded, and the three discretizations converge quickly also close to the end of
the loading. With the damaged double stress (:math:`\beta = 1`) the regularization vanishes with the damage, the
strain becomes singular in the middle of the zone, and the state close to failure converges more slowly. In turn,
:math:`\beta = 1` gives a zone of constant width that fails at a finite load, as a crack band with a finite fracture
energy, whereas with :math:`\beta = 0` the load does not vanish at a finite displacement and the widening zone keeps
dissipating energy. The elastic double stress therefore suits the softening up to strong damage, as in shear bands;
for complete separation, :math:`\beta = 1` (or a value close to it) is the consistent choice. In structure,
:math:`\beta = 0` corresponds to the local second gradient models of Chambon and coworkers, with an inelastic first
gradient part and an elastic second gradient part.

The decreasing interactions (:math:`\eta > 0`) remove the double stress earlier in the course of the damage than the
linear function. The analytical solutions and the studies below are for the linear function (:math:`\eta = 0`).

Properties of the model
^^^^^^^^^^^^^^^^^^^^^^^

- For :math:`l = 0` the model is the classical one with local damage; below the yield stress it is
  :doc:`straingradientlinearelastic`.
- The stress update is the return mapping of the classical model for the effective stress, applied to the elastic
  trial strain :math:`\boldsymbol\varepsilon - \boldsymbol\varepsilon^\mathrm{p}_n`, followed by the explicit
  evaluation of the damage: the model depends on the total deformation and on the state at the beginning of the
  increment only. As the effective stress does not soften, the return mapping has a unique solution for any
  :math:`\varepsilon_\mathrm{f} > 0`; there is no bound on the softening as in :doc:`straingradientvonmises`.
- In a plastic step the tangent :math:`\partial\boldsymbol P/\partial\boldsymbol F` is not symmetric, and for
  :math:`\beta > 0` the double stress depends on the strain by the damage
  (:math:`\partial\boldsymbol Q/\partial\boldsymbol F \ne \boldsymbol 0`).
- The dissipated energy is a state variable. Its increment is the plastic work
  :math:`f_\mathrm{y}\,\varepsilon_\mathrm{f}\,\Delta\omega` (exact for the exponential damage law) and the energy
  :math:`Y\,\Delta\omega` released by the damage, with :math:`Y` at the end of the increment: the error of the energy
  balance is of first order in the size of the load steps.
- With the elastic double stress (:math:`\beta = 0`) the localization zone widens throughout the loading. On
  discretizations that are not symmetric to the zone this demands more of the path following than the other coupling,
  see :ref:`straingradientdamagepathfollowing`.
- The model is geometrically linear. It implements the interface
  ``Marmot::Materials::MaterialStrainGradientFiniteStrain`` (see :doc:`straingradientelasticity`), in which the first
  Piola-Kirchhoff stress is the Cauchy stress :math:`\boldsymbol\sigma` and no distinction is made between the
  configurations.

Material properties
-------------------

The material is registered as ``STRAINGRADIENTVONMISESDAMAGE``.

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
     - :math:`f_\mathrm{y}`
     - Yield stress of the effective stress (:math:`> 0`)
   * - 3
     - :math:`\varepsilon_\mathrm{f}`
     - Softening strain of the damage law (:math:`> 0`)
   * - 4
     - :math:`l`
     - Internal length (:math:`\ge 0`)
   * - 5
     - :math:`\beta`
     - Coupling of the damage to the double stress, the share of the double stress lost at complete damage
       (:math:`0 \le \beta \le 1`; optional, default 0)
   * - 6
     - :math:`\eta`
     - Rate of decrease of the interactions (:math:`\ge 0`; optional, default 0: linear; requires :math:`\beta`)
   * - 7
     - :math:`\rho`
     - Density (optional; requires :math:`\eta`)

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
     - Plastic strain :math:`\boldsymbol\varepsilon^\mathrm{p}` in Voigt notation (xx, yy, zz, xy, xz, yz) with
       engineering shear strains
   * - ``kappa``
     - 1
     - Equivalent plastic strain :math:`\kappa`
   * - ``omega``
     - 1
     - Damage :math:`\omega`
   * - ``dissipated energy``
     - 1
     - Dissipated energy per unit volume: the plastic work and the energy released by the damage

.. _straingradientdamagelocalization:

Localization benchmarks
-----------------------

The mesh objectivity of the model is investigated with the two localization problems of
:ref:`straingradientlocalization`, the shear layer and the tension test
(``TestStrainGradientDamageLocalization`` in ``modules/cells/StrainGradientCell/test/damageLocalization.cpp``), with
the same host, the same three discretizations (the RKPM, and the MPM on B-spline grids of order 2 and 3) and the same
indirect displacement control by a strain component at the weakest material point. The material is the one of those
benchmarks, :math:`E = 1000`, :math:`\nu = 0.25` (:math:`G = 400`) and :math:`\tau_\mathrm{y} = 1`, and the softening
strain :math:`\varepsilon_\mathrm{f} = 0.01299` (:math:`\gamma_\mathrm{f} = 9\,\gamma_\mathrm{y}`) gives
:math:`r = 1/3`: at the onset of yielding, the tangent modulus is the one of the linear softening there. Each problem
is solved with the damaged double stress (:math:`\beta = 1`), with the elastic one (:math:`\beta = 0`) and for the
classical continuum (:math:`l = 0`). The loading ends where 5 % of the strength is left at the weakest point,
:math:`\omega = 0.95`.

The yield stress is reduced by 2 % at an imperfection, which lies in the middle of the layer and of the block here,
such that the discretizations are symmetric to it. With the imperfection next to the middle, as in the benchmarks of
:doc:`straingradientvonmises`, the results of the strain gradient continuum are the same wherever both are available,
but for :math:`\beta = 0` the solver loses the path in most runs of the shear layer, see
:ref:`below <straingradientdamagepathfollowing>`.

Shear layer
^^^^^^^^^^^

The tables list the state of the layer of the height :math:`H = 1` at the shear force
:math:`\bar\tau = 0.6\,\tau_\mathrm{y}` beyond the peak for :math:`l = 0.02\,H` and for :math:`l = 0`, on 10 to 160
background cells across the layer. The displacement :math:`10^3\,\Delta` (2.48 at the peak; solution of the
perfect layer above: 7.545 for :math:`\beta = 1` and 8.636 for :math:`\beta = 0`):

.. list-table::
   :header-rows: 2

   * -
     - :math:`\beta = 1`
     -
     -
     - :math:`\beta = 0`
     -
     -
     - :math:`l = 0`
     -
     -
   * - cells
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 10
     - 7.614
     - 7.456
     - 7.081
     - 8.763
     - 9.086
     - 8.587
     - 4.390
     - 3.315
     - 4.501
   * - 20
     - 7.446
     - 7.479
     - 7.455
     - 8.623
     - 8.632
     - 8.550
     - 2.933
     - 2.401
     - 2.988
   * - 40
     - 7.468
     - 7.459
     - 7.482
     - 8.581
     - 8.586
     - 8.566
     - 2.211
     - 1.948
     - 2.239
   * - 80
     - 7.480
     - 7.478
     - 7.480
     - 8.568
     - 8.570
     - 8.565
     - 1.854
     - 1.723
     - 1.868
   * - 160
     - 7.481
     - 7.480
     - 7.481
     - 8.565
     - 8.566
     - 8.565
     - 1.677
     - 1.611
     - 1.683

and the dissipation :math:`10^3\,D` per unit area of the layer (solution of the perfect layer: 3.773 for
:math:`\beta = 1` and 4.703 for :math:`\beta = 0`):

.. list-table::
   :header-rows: 2

   * -
     - :math:`\beta = 1`
     -
     -
     - :math:`\beta = 0`
     -
     -
     - :math:`l = 0`
     -
     -
   * - cells
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 10
     - 3.974
     - 3.939
     - 3.683
     - 4.866
     - 4.936
     - 4.710
     - 2.163
     - 1.343
     - 2.230
   * - 20
     - 3.764
     - 3.782
     - 3.718
     - 4.689
     - 4.706
     - 4.634
     - 1.070
     - 0.666
     - 1.104
   * - 40
     - 3.728
     - 3.731
     - 3.720
     - 4.647
     - 4.651
     - 4.634
     - 0.531
     - 0.331
     - 0.547
   * - 80
     - 3.722
     - 3.723
     - 3.720
     - 4.637
     - 4.638
     - 4.634
     - 0.264
     - 0.165
     - 0.272
   * - 160
     - 3.720
     - 3.721
     - 3.720
     - 4.635
     - 4.635
     - 4.634
     - 0.132
     - 0.082
     - 0.136

In the strain gradient continuum the three discretizations converge to the same solution, for both couplings: from 80
cells on they agree within 0.1 %. The solution differs from the one of the perfect layer by about :math:`-0.8\,\%` in
the displacement and by about :math:`-1.4\,\%` in the dissipation, which is the effect of the imperfection: with an
imperfection of 1 % both differences are half as large (cubic B-splines, 80 cells). The zone of plastic loading is as
wide as in the analytical solutions: :math:`0.338\,H` throughout for :math:`\beta = 1` (solution: :math:`0.338\,H`),
and for :math:`\beta = 0` :math:`0.45\,H` at this load and :math:`0.68\,H` at the end of the loading (solution:
:math:`0.455\,H` and :math:`0.68\,H`).

The two couplings differ in how the loading ends. For :math:`\beta = 0`, 5 % of the strength is left at the weakest
point at the load :math:`0.325\,\tau_\mathrm{y}` to :math:`0.326\,\tau_\mathrm{y}` from 20 cells on (solution:
:math:`0.3256\,\tau_\mathrm{y}`), and the zone keeps widening. For :math:`\beta = 1` the layer fails at the load
:math:`0.513\,\tau_\mathrm{y}`, where the strain in the middle of the zone becomes singular. The discretizations
approach this state more slowly than the state at :math:`0.6\,\tau_\mathrm{y}`. The load, in terms of
:math:`\tau_\mathrm{y}`, at which 5 % of the strength is left at the weakest point (solution of the perfect layer:
0.5375):

.. list-table::
   :header-rows: 1

   * - cells
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 10
     - 0.397
     - 0.477
     - 0.383
   * - 20
     - 0.504
     - 0.522
     - 0.519
   * - 40
     - 0.530
     - 0.531
     - 0.534
   * - 80
     - 0.535
     - 0.535
     - 0.536
   * - 160
     - 0.536
     - 0.536
     - 0.536

In the classical continuum the zone is 1.3 to 1.5 cells wide whatever the size of the cells. The dissipation is
proportional to the cell size and vanishes with mesh refinement, and the load-displacement curve snaps back, from 40
cells on below the displacement at the peak (:math:`10^3\,\Delta = 2.45`) and towards the elastic unloading line
:math:`\Delta = H\,\bar\tau/G` (:math:`10^3\,\Delta = 1.5`). Moreover, the result depends on the place of the
imperfection in the grid: with the imperfection next to the middle of the layer, the dissipation is lower by 38 %
with the RKPM and by 32 % with the cubic B-splines on all grids (it is unchanged with the quadratic ones), while the
one of the strain gradient continuum with :math:`\beta = 1` changes by less than 0.4 % on 20 cells and by at most
0.02 % from 80 cells on.

Tension test
^^^^^^^^^^^^

The block :math:`B \times H = 1 \times 2` is pulled between two frictionless platens in plane strain, and beyond the
stress :math:`\sigma_\mathrm{y} = \sqrt3\,\tau_\mathrm{y}/\sqrt{1 - \nu + \nu^2}` a shear band crosses it through the
imperfection. The tables list the state at the load :math:`0.75\,\sigma_\mathrm{y}` for :math:`l = 0.015\,B` and for
:math:`l = 0`, on :math:`n \times 2n` background cells. The displacement :math:`10^3\,\Delta` (3.60 at the peak):

.. list-table::
   :header-rows: 2

   * -
     - :math:`\beta = 1`
     -
     -
     - :math:`\beta = 0`
     -
     -
     - :math:`l = 0`
     -
     -
   * - :math:`n`
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 8
     - 4.776
     - 4.873
     - 4.655
     - 5.002
     - 5.092
     - 4.876
     - 4.157
     - 4.243
     - 4.059
   * - 16
     - 4.543
     - 4.563
     - 4.508
     - 4.826
     - 4.847
     - 4.794
     - 3.406
     - 3.471
     - 3.378
   * - 24
     - 4.522
     - 4.529
     - 4.509
     - 4.804
     - 4.813
     - 4.790
     - 3.172
     - 3.216
     - 3.154
   * - 32
     - 4.516
     - 4.520
     - 4.509
     - 4.797
     - 4.802
     - 4.790
     - 3.054
     - 3.087
     - 3.041

and the dissipation :math:`10^3\,D` per unit area of the platens:

.. list-table::
   :header-rows: 2

   * -
     - :math:`\beta = 1`
     -
     -
     - :math:`\beta = 0`
     -
     -
     - :math:`l = 0`
     -
     -
   * - :math:`n`
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 8
     - 3.111
     - 3.264
     - 2.932
     - 3.416
     - 3.563
     - 3.224
     - 2.249
     - 2.381
     - 2.105
   * - 16
     - 2.676
     - 2.718
     - 2.611
     - 3.105
     - 3.140
     - 3.051
     - 1.091
     - 1.187
     - 1.048
   * - 24
     - 2.632
     - 2.649
     - 2.606
     - 3.067
     - 3.082
     - 3.044
     - 0.728
     - 0.794
     - 0.700
   * - 32
     - 2.619
     - 2.628
     - 2.605
     - 3.055
     - 3.064
     - 3.043
     - 0.544
     - 0.594
     - 0.525

In the strain gradient continuum the results converge for both couplings: between :math:`n = 24` and :math:`n = 32`
the displacement changes by at most 0.2 % and the dissipation by at most 0.8 % (with the cubic B-splines by at most
0.1 % and 0.25 % from :math:`n = 16` on), and at :math:`n = 32` the three discretizations agree within 0.3 % in the
displacement and within 0.9 % in the dissipation. At the end of the loading the shear band has the participating
volume :math:`0.19\,B^2` for :math:`\beta = 1` and, widened, :math:`0.46\,B^2` for :math:`\beta = 0`. As in the shear
layer, the state close to the failure of the model with :math:`\beta = 1` converges more slowly. The load, in terms of
:math:`\sigma_\mathrm{y}`, at which 5 % of the strength is left at the weakest point:

.. list-table::
   :header-rows: 1

   * - :math:`n`
     - RKPM
     - MPM, p = 2
     - MPM, p = 3
   * - 8
     - 0.366
     - 0.388
     - 0.356
   * - 16
     - 0.505
     - 0.504
     - 0.518
   * - 24
     - 0.539
     - 0.540
     - 0.552
   * - 32
     - 0.551
     - 0.551
     - 0.558

For :math:`\beta = 0` this load is :math:`0.365\,\sigma_\mathrm{y}` on all three discretizations at :math:`n = 32`
(0.358 to 0.369 at :math:`n = 8`). In the classical continuum the dissipation and the participating volume of the
band are proportional to the cell size (:math:`V_\mathrm{p} = 0.28\,B^2` at :math:`n = 8` and :math:`0.07\,B^2` at
:math:`n = 32`), and from :math:`n = 16` on the displacement falls below the one at the peak.

Hence the answer to the question of mesh objectivity is the one of :doc:`straingradientvonmises`: with an internal
length :math:`l > 0`, the response of the model with damage is independent of the discretization for both couplings,
in shear and in tension, and without it the dissipation vanishes with mesh refinement. What is particular to the
damage model is the end of the loading: the failure of the model with :math:`\beta = 1` at a finite load needs finer
discretizations than the softening before it.

.. _straingradientdamagepathfollowing:

Path following
^^^^^^^^^^^^^^

Beyond the peak, the discretized equations have more than one solution, and the damage model adds to the difficulties
of following the localized one. Two observations were made in the study.

**Jumps to other solutions.** With the imperfection next to the middle and :math:`\beta = 0`, two runs of the tension
test (RKPM, :math:`n = 8` and :math:`n = 16`) converged in one step from the loads :math:`0.45\,\sigma_\mathrm{y}` and
:math:`0.43\,\sigma_\mathrm{y}` to a solution without load. The solver of the host therefore takes a criterion for the
admissibility of a converged step (``SteppingSolver::admissible``): the localization problems reject a step in which
the load falls to less than half and repeat it with half the size. With this criterion both runs follow the path to
the end.

**Loss of the path with a widening zone.** With the imperfection next to the middle of the body
(:math:`y = 0.513\,H`), the discretizations are not symmetric to the localization zone. All 27 runs with
:math:`\beta = 1` and 11 of the 12 runs of the tension test with :math:`\beta = 0` reach the end of the loading, with
the results above (within 0.01 % in the tension test and, from 80 cells on, within 0.02 % in the shear layer). Of the
15 runs of the shear layer with :math:`\beta = 0`, however, only three reach it. The others end at loads between
:math:`0.81\,\tau_\mathrm{y}` and :math:`0.35\,\tau_\mathrm{y}`, where the load steps become ever smaller without a
converged solution. Up to there, these runs agree with the ones above within 0.2 % from 20 cells on. In these runs
Newton's method ends in a cycle of six to seven states with relative residuals between :math:`10^{-8}` and
:math:`10^{-6}`, in which the material points at the edge of the zone switch between plastic loading and elastic
unloading and the determinant of the tangent changes its sign. A line search does not help, nor does the control of
the mean strain of a part of the layer instead of the strain at one point. With the tolerance :math:`10^{-6}` instead
of :math:`10^{-8}` for the relative residual, 9 of the 12 runs reach the end of the loading, and their final state is
the one of the runs above. Whether the path of the discretized problem has a bifurcation or a turning point at these
states has not been investigated. The results for :math:`\beta = 0` are therefore given for the imperfection in the
middle.

The automated test (``TestStrainGradientDamageLocalization``) solves the shear layer with :math:`l = 0.03\,H` on 8 and
16 cells for :math:`\beta = 1` and on 16 cells for :math:`\beta = 0` and compares the width of the zone, the strength
that is left, the displacement and, for :math:`\beta = 1`, the equivalent plastic strain with the analytical
solutions at the load :math:`0.75\,\tau_\mathrm{y}`. It requires that the dissipation of the classical continuum is
proportional to the cell size, lets a shear band form in the tension test on :math:`4 \times 8` cells for the three
variants, and checks the peak of the load and the energy balance of every run. Called with a directory, the
executable runs the study of this page.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::StrainGradientVonMisesDamage
   :allow-dot-graphs:
