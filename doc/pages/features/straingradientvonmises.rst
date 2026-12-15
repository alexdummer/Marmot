.. _straingradientvonmises:

Strain gradient von Mises plasticity
====================================

Theory
------

The model is the geometrically linear von Mises plasticity with isotropic hardening or softening in a strain gradient
continuum with a single internal length :math:`l`: a *local second gradient model* in the sense of Chambon, Caillerie
and Matsushima. It combines two existing models. Its first gradient part is the classical model :doc:`vonmises`, its
second gradient part the one of :doc:`straingradientlinearelastic`. With the infinitesimal strain
:math:`\varepsilon_{ij} = \tfrac12 (H_{ij} + H_{ji})`, :math:`\boldsymbol H = \boldsymbol F - \boldsymbol I`, its
gradient :math:`\varepsilon_{ij,k} = \tfrac12 (G_{ijk} + G_{jik})` and the plastic strain
:math:`\boldsymbol\varepsilon^\mathrm{p}`, the free energy density is

.. math::

   \psi = \tfrac12\,(\varepsilon_{ij} - \varepsilon^\mathrm{p}_{ij})\,C_{ijkl}\,(\varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl})
        + \tfrac12\,l^2\,\varepsilon_{ij,m}\,C_{ijkl}\,\varepsilon_{kl,m},

with the isotropic elasticity tensor :math:`\mathbb C`. The stress and the double stress are

.. math::

   \sigma_{ij} = C_{ijkl}\,(\varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl}), \qquad
   Q_{ijk} = l^2\,C_{ijmn}\,\varepsilon_{mn,k} :

the double stress is elastic and depends on the gradient of the total strain, the plastic flow is local. The yield
function and the associated flow rule are those of the classical model,

.. math::

   f = \| \boldsymbol s \| - \sqrt{\tfrac23}\,f_\mathrm{y}(\kappa), \qquad
   \dot{\boldsymbol\varepsilon}^\mathrm{p} = \dot\lambda\,\frac{\boldsymbol s}{\| \boldsymbol s \|}, \qquad
   \dot\kappa = \sqrt{\tfrac23}\,\dot\lambda,

with the stress deviator :math:`\boldsymbol s`, the equivalent plastic strain :math:`\kappa` and the yield stress

.. math::

   f_\mathrm{y}(\kappa) = \max\left( f_\mathrm{y}^0 + H_\mathrm{lin}\,\kappa
     + \Delta f_\mathrm{y} \left( 1 - \mathrm{e}^{-\delta\kappa} \right),\ 0 \right),

which softens for :math:`H_\mathrm{lin} < 0` (linearly, down to zero) and for :math:`\Delta f_\mathrm{y} < 0`
(exponentially, down to the residual yield stress :math:`f_\mathrm{y}^0 + \Delta f_\mathrm{y}`). The dissipation
:math:`\boldsymbol\sigma : \dot{\boldsymbol\varepsilon}^\mathrm{p} = f_\mathrm{y}\,\dot\kappa \ge 0` is the one of
the classical model.

Softening and the width of the localization zone
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In a softening classical continuum, the strain localizes in a zone whose width is set by the discretization: the
load-displacement curve and the dissipated energy depend on the mesh, and the dissipation vanishes with mesh
refinement. Here, the second gradient term penalizes gradients of the strain and sets the width. For a
one-dimensional localization mode with the strain :math:`\varepsilon(s)`, the elastic modulus :math:`C` and the
(negative) tangent modulus :math:`C_\mathrm{t}` in plastic loading, the equilibrium equation

.. math::

   \sigma(\varepsilon) - l^2\,C\,\varepsilon_{,ss} = \mathrm{const}

has harmonic solutions with the wave length :math:`2\pi l \sqrt{C/|C_\mathrm{t}|}` in the softening zone, and solutions
that decay exponentially over the length :math:`l` where the material unloads elastically. For the shear layer with
linear softening this gives a closed-form solution with a localization zone of the width

.. math::

   w = \frac{2 l}{r} \left( \pi - \arctan r \right), \qquad r = \sqrt{\frac{|G_\mathrm{t}|}{G}}, \qquad
   G_\mathrm{t} = \frac{G\,h}{G + h}, \qquad h = \frac{H_\mathrm{lin}}{3},

against which the model is verified with RKPM and MPM, see :ref:`straingradientlocalization`. As the second gradient
part remains elastic, the zone is the wider the smaller :math:`|C_\mathrm{t}|` is; with a softening law whose slope
decreases (the exponential term), it widens in the course of the loading.

Properties of the model
^^^^^^^^^^^^^^^^^^^^^^^

- For :math:`l = 0` the classical model :doc:`vonmises` is recovered; below the yield stress the model is
  :doc:`straingradientlinearelastic`.
- The stress update is the return mapping of the classical model, applied to the elastic trial strain
  :math:`\boldsymbol\varepsilon - \boldsymbol\varepsilon^\mathrm{p}_n`: the model depends on the total deformation and
  on the plastic state at the beginning of the increment only. The tangent
  :math:`\partial\boldsymbol P/\partial\boldsymbol F` is the algorithmic tangent of the return mapping,
  :math:`\partial\boldsymbol Q/\partial\boldsymbol G` is constant, and the cross terms vanish.
- The softening is bounded by :math:`\mathrm{d}f_\mathrm{y}/\mathrm{d}\kappa > -3G`: beyond, the stress-strain
  relation of a material point snaps back and the return mapping has no unique solution. The constructor rejects such
  properties.
- The softening is one of the yield stress, and the material unloads with the elastic stiffness. In
  :doc:`straingradientvonmisesdamage` the softening results from damage instead, which may also reduce the double
  stress.
- The model is geometrically linear. It implements the interface
  ``Marmot::Materials::MaterialStrainGradientFiniteStrain`` (see :doc:`straingradientelasticity`), in which the first
  Piola-Kirchhoff stress is the Cauchy stress :math:`\boldsymbol\sigma` and no distinction is made between the
  configurations.

Material properties
-------------------

The material is registered as ``STRAINGRADIENTVONMISES``.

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
     - Plastic strain :math:`\boldsymbol\varepsilon^\mathrm{p}` in Voigt notation (xx, yy, zz, xy, xz, yz) with
       engineering shear strains
   * - ``kappa``
     - 1
     - Equivalent plastic strain :math:`\kappa`

.. _straingradientlocalization:

Localization benchmarks
-----------------------

The mesh objectivity of the softening model is investigated with two localization problems, in shear and in tension
(``TestStrainGradientLocalization`` in ``modules/cells/StrainGradientCell/test/localization.cpp``). The host and the
three discretizations are those of the benchmarks of :doc:`straingradientelasticity`: the RKPM, and the MPM on
B-spline grids of order 2 and 3. Both are plane strain problems with :math:`E = 1000`, :math:`\nu = 0.25`
(:math:`G = 400`), the yield stress :math:`\tau_\mathrm{y} = f_\mathrm{y}^0/\sqrt3 = 1` in shear and linear softening
with :math:`H_\mathrm{lin} = -0.3\,G`, i.e. :math:`h = -0.1\,G`, :math:`G_\mathrm{t} = -G/9` and :math:`r = 1/3`. Each
problem is solved with an internal length :math:`l > 0` and for the classical continuum, :math:`l = 0`.

The localization is triggered by an imperfection: the yield stress is reduced by 2 % in a small region. Beyond the
peak of the load, the displacement of the loaded boundary may snap back. The loading is therefore controlled by a
strain component at the weakest material point, which grows throughout: it is prescribed, and the displacement of the
loaded boundary is an additional unknown. Beyond the first yield the solution is not unique, since the homogeneous
state remains an equilibrium state. The localized path is followed only if the steps are small where the first points
yield, such that a step does not take all of the material beyond the yield stress at once.

The solutions are compared at a fixed load beyond the peak by the displacement :math:`\Delta` of the loaded boundary
and by the dissipation :math:`D` per unit area of the loaded boundary, and the localization zone is measured by its
*participating volume*

.. math::

   V_\mathrm{p} = \frac{\left( \int \kappa\,\mathrm{d}V \right)^2}{\int \kappa^2\,\mathrm{d}V},

the volume of a zone with a uniform equivalent plastic strain (per unit area of the loaded boundary in the shear
layer: the participating width :math:`w_\mathrm{p}`).

Shear layer
^^^^^^^^^^^

A layer of the height :math:`H = 1` is sheared, :math:`u_x(0) = 0` and :math:`u_x(H) = \Delta`, without double
tractions at both ends. With the shear strain :math:`\gamma = u_{x,y}` and the shear stress :math:`\tau(\gamma)` of
the classical model, equilibrium is

.. math::

   \tau(\gamma) - l^2\,G\,\gamma_{,yy} = \bar\tau

with the shear force :math:`\bar\tau` per unit area. Beyond the yield stress, the solution with a localization zone at
:math:`y_0` and elastic unloading elsewhere is, with :math:`A = (\tau_\mathrm{y} - \bar\tau)/|G_\mathrm{t}|` and
:math:`\gamma_\mathrm{y} = \tau_\mathrm{y}/G`,

.. math::

   \gamma = \begin{cases}
     \gamma_\mathrm{y} + A \left( 1 + \sqrt{1 + r^2}\,\cos\dfrac{r\,(y - y_0)}{l} \right)
       & |y - y_0| \le \dfrac{w}{2}, \\[2ex]
     \gamma_\mathrm{y} - A\,r^2 \left( 1 - \exp\left( -\dfrac{|y - y_0| - w/2}{l} \right) \right)
       & \text{elsewhere},
   \end{cases}

with the constant width :math:`w` of the zone given above. The load-displacement curve descends linearly,

.. math::

   \Delta = \frac{H\,\bar\tau}{G} + \left( \tau_\mathrm{y} - \bar\tau \right) \left( w + 2l \right)
            \left( \frac{1}{|G_\mathrm{t}|} + \frac{1}{G} \right),

and the participating width is

.. math::

   w_\mathrm{p} = \frac{(w + 2l)^2}{w \left( 1 + \tfrac12 (1 + r^2) \right) + 3l} .

The solution holds while the zone is far from the ends of the layer and until the yield stress is exhausted in the
middle of the zone, at :math:`\bar\tau = \tau_\mathrm{y} \sqrt{1 + r^2}/(1 + \sqrt{1 + r^2})`. For the classical
continuum, a zone of the width :math:`w_h` with a uniform strain snaps back if
:math:`w_h < H/(1 + G/|G_\mathrm{t}|) = 0.1\,H`.

The tables list the state at :math:`\bar\tau = 0.6\,\tau_\mathrm{y}` for :math:`l = 0.02\,H` (:math:`w = 0.338\,H`,
:math:`w_\mathrm{p} = 0.244\,H`) and for :math:`l = 0`, on 10 to 160 background cells across the layer. The
displacement :math:`10^3\,\Delta` (:math:`2.47` at the peak, analytical solution for :math:`l = 0.02\,H`: 5.284):

.. list-table::
   :header-rows: 2

   * -
     - :math:`l = 0.02\,H`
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
   * - 10
     - 5.535
     - 5.533
     - 5.230
     - 2.850
     - 2.844
     - 3.033
   * - 20
     - 5.285
     - 5.295
     - 5.206
     - 2.168
     - 2.169
     - 2.258
   * - 40
     - 5.221
     - 5.227
     - 5.203
     - 1.831
     - 1.833
     - 1.876
   * - 80
     - 5.207
     - 5.209
     - 5.203
     - 1.665
     - 1.665
     - 1.688
   * - 160
     - 5.204
     - 5.205
     - 5.203
     - 1.582
     - 1.582
     - 1.594

and the dissipation :math:`10^3\,D` (analytical solution for :math:`l = 0.02\,H`: 2.611):

.. list-table::
   :header-rows: 2

   * -
     - :math:`l = 0.02\,H`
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
   * - 10
     - 2.752
     - 2.842
     - 2.570
     - 1.059
     - 1.046
     - 1.198
   * - 20
     - 2.614
     - 2.622
     - 2.535
     - 0.523
     - 0.520
     - 0.590
   * - 40
     - 2.554
     - 2.557
     - 2.537
     - 0.259
     - 0.259
     - 0.293
   * - 80
     - 2.540
     - 2.541
     - 2.536
     - 0.129
     - 0.128
     - 0.146
   * - 160
     - 2.537
     - 2.538
     - 2.536
     - 0.064
     - 0.064
     - 0.073

In the strain gradient continuum the three discretizations converge to the same solution, with a participating width
of :math:`0.242\,H`. It differs from the analytical solution of the perfect layer by :math:`-1.5\,\%` in the
displacement and by :math:`-2.9\,\%` in the dissipation, which is the effect of the imperfection: with an
imperfection of 1 % and of 0.5 %, the difference in the dissipation is :math:`-1.4\,\%` and :math:`-0.7\,\%`. The
results hardly depend on the size of the load steps: with steps eight times as large, the displacement and the
dissipation change by less than 0.3 %. In the classical continuum, the zone is 1.3 to 1.5 cells wide whatever the size of the cells. The dissipation
is proportional to the cell size and vanishes with mesh refinement, and from 20 cells on the load-displacement curve
snaps back, towards the elastic unloading line :math:`\Delta = H\,\bar\tau/G` (:math:`10^3\,\Delta = 1.5`).

Tension test
^^^^^^^^^^^^

The block :math:`B \times H = 1 \times 2` is pulled between two frictionless platens, :math:`u_y = 0` at the bottom
and :math:`u_y = \Delta` at the top; the lateral faces are free, and there are no double tractions. Up to the stress
:math:`\sigma_\mathrm{y} = \sqrt3\,\tau_\mathrm{y}/\sqrt{1 - \nu + \nu^2}` the block is in a homogeneous state. Beyond,
a shear band forms that crosses the block from one free face to the other, through the imperfection next to the
middle of the block. (A one-dimensional bar is not a localization problem for this model: in uniaxial strain the
pressure carries the load, and the bar does not soften.) The tables list the state at the load
:math:`0.75\,\sigma_\mathrm{y}` for :math:`l = 0.015\,B` and for :math:`l = 0`, on :math:`n \times 2n` background
cells. The displacement :math:`10^3\,\Delta` (3.60 at the peak):

.. list-table::
   :header-rows: 2

   * -
     - :math:`l = 0.015\,B`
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
   * - 8
     - 4.297
     - 4.381
     - 4.201
     - 3.837
     - 3.920
     - 3.767
   * - 16
     - 4.080
     - 4.103
     - 4.046
     - 3.261
     - 3.312
     - 3.235
   * - 24
     - 4.055
     - 4.065
     - 4.041
     - 3.053
     - 3.103
     - 3.024
   * - 32
     - 4.048
     - 4.054
     - 4.040
     - 2.913
     - 2.952
     - –

and the dissipation :math:`10^3\,D`:

.. list-table::
   :header-rows: 2

   * -
     - :math:`l = 0.015\,B`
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
   * - 8
     - 2.543
     - 2.681
     - 2.388
     - 1.871
     - 2.000
     - 1.759
   * - 16
     - 2.145
     - 2.188
     - 2.085
     - 0.920
     - 1.000
     - 0.879
   * - 24
     - 2.102
     - 2.119
     - 2.076
     - 0.553
     - 0.642
     - 0.498
   * - 32
     - 2.089
     - 2.098
     - 2.075
     - 0.310
     - 0.374
     - –

In the strain gradient continuum the solutions converge: the band is inclined by 42° to the platens, and its
participating volume of :math:`0.246\,B^2` to :math:`0.250\,B^2` agrees with that of a band of the length
:math:`B/\cos 42° = 1.35\,B` with the participating width :math:`0.183\,B` of the shear layer solution above. In the
classical continuum the band is as narrow as the cells allow, the dissipation decreases at least in proportion to the
cell size, and the load-displacement curve snaps back from :math:`n = 16` on. The equilibrium path is then hard to
follow: on the cubic grid with :math:`n = 32` the path following fails shortly beyond the peak, at
:math:`0.95\,\sigma_\mathrm{y}` (no entry in the tables).

The choice of the path is more delicate in the tension test than in the shear layer. With steps four and eight times
as large, the shear layer is solved as before, whereas some discretizations of the tension test remain on the
homogeneous path or do not converge; with steps twice as large, all of them follow the shear band.

The automated test solves the shear layer with :math:`l = 0.03\,H` and with :math:`l = 0` on 8 and 16 cells with the
three discretizations. It requires the agreement with the analytical solution within the effect of the imperfection
and of the discretization for :math:`l = 0.03\,H`, and a zone width and a dissipation proportional to the cell size
for :math:`l = 0`. Of the tension test, it solves one coarse grid (:math:`4 \times 8` cells, MPM with p = 2), on which
it requires the shear band to form. The tables above are the result of the study on the finer discretizations, which
the test executable runs when it is called with a directory for the results as its argument.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::StrainGradientVonMises
   :allow-dot-graphs:
