Gradient-enhanced finite-strain ductile damage
==============================================

A finite-strain J2 plasticity model with a triaxiality-dependent, implicit-gradient (nonlocal) ductile damage for
metals, implementing ``Marmot::Materials::MaterialGradientEnhancedFiniteStrain``. It can be used with every consumer
of that interface, e.g. the gradient-enhanced finite-strain displacement element and the gradient-enhanced meshfree
material point and particle. It is registered as ``GRADIENTENHANCEDFINITESTRAINDUCTILEDAMAGE``.

The plasticity hardens; the softening that leads to localization and failure is the damage's alone. The damage is
driven by the plastic strain weighted by the stress triaxiality, and regularized by the implicit gradient of this
driver, in the spirit of the nonlocal, triaxiality-dependent ductile damage models of Engelen, Geers & Baaijens (2003)
and Mediavilla, Peerlings & Geers (2006).

Theory
------

**Kinematics and elasticity** are those of :doc:`finitestrainj2plasticity` and
:doc:`gradientenhancedfinitestraindruckerprager`: the multiplicative split :math:`\boldsymbol{F} =
\boldsymbol{F}^{\rm e}\boldsymbol{F}^{\rm p}` with the plastic deformation gradient as state variable, and the
compressible Neo-Hooke model of Pence-Gou (variant B) in the elastic stretch,

.. math::

   \Psi = \frac{K}{8}\left(J^2 + J^{-2} - 2\right) + \frac{G}{2}\left(I_1 J^{-2/3} - 3\right),

in :math:`J = \det\boldsymbol{F}^{\rm e}` and :math:`I_1 = \operatorname{tr}\boldsymbol{C}^{\rm e}`.

**Plasticity.** The von Mises yield function on the Mandel stress :math:`\boldsymbol{M} = \boldsymbol{C}^{\rm
e}\boldsymbol{S}` with isotropic Voce and linear hardening, and the associated flow integrated with the exponential
map,

.. math::

   f = \sigma_{\rm eq}(\boldsymbol{M}) - \sigma_y(\alpha), \qquad
   \sigma_y = f_y + (f_{y,\infty} - f_y)\left(1 - e^{-\delta\alpha}\right) + H\alpha, \qquad
   \boldsymbol{F}^{\rm e,trial} = \boldsymbol{F}\,(\boldsymbol{F}^{\rm p}_n)^{-1}
   = \boldsymbol{F}^{\rm e}\exp\left(\Delta\lambda\,\boldsymbol{N}\right), \qquad
   \boldsymbol{N} = \frac32\,\frac{\operatorname{dev}\boldsymbol{M}}{\sigma_{\rm eq}},

with :math:`\sigma_{\rm eq} = \sqrt{\tfrac32\operatorname{dev}\boldsymbol{M}:\operatorname{dev}\boldsymbol{M}}`. The
flow is isochoric, and :math:`\Delta\alpha = \Delta\lambda` is the increment of the equivalent plastic logarithmic
strain. Without damage the model coincides with :doc:`finitestrainj2plasticity`.

**Damage driver.** The local damage variable accumulates the plastic strain weighted by the stress triaxiality
:math:`\eta = p/\sigma_{\rm eq}` (:math:`p = \tfrac13\operatorname{tr}\boldsymbol{M}`; the Mandel and the Kirchhoff
stress have the same invariants) of the end of the increment,

.. math::

   \Delta\alpha_D = w(\eta)\,\Delta\lambda, \qquad w(\eta) = e^{c\,(\eta - 1/3)} .

The weight is the void growth rate of Rice & Tracey (1969), :math:`\dot R/R \propto e^{3\eta/2}\,\dot\varepsilon^{\rm
p}` for :math:`c = 3/2`, normalized to uniaxial tension (:math:`\eta = 1/3`, :math:`w = 1`): shear
(:math:`\eta = 0`) damages more slowly, the constrained tension in a neck or ahead of a notch
(:math:`\eta \approx 0.6 \dots 1`) faster. :math:`c = 0` gives a damage driven by the plastic strain alone. The
damage threshold :math:`\kappa_0` is then the plastic strain at the onset of damage in uniaxial tension; the
threshold at the triaxiality :math:`\eta` (in a proportional loading) is :math:`\kappa_0 e^{-c(\eta - 1/3)}`, the
exponential failure locus of the Johnson-Cook model (with :math:`D_1 = 0`).

**Nonlocal regularization.** The local damage variable is the source :math:`L = \alpha_D` of the nonlocal balance
:math:`\bar N - l^2\nabla^2\bar N = L`. The damage follows from the (over-)nonlocal weighting of the local and the
nonlocal measure, with a history maximum that makes it irreversible, and sets in at :math:`\kappa_0`,

.. math::

   \kappa = \max_t\left(m\,\bar N + (1-m)\,\alpha_D\right),\qquad
   \omega = \min\left(1 - e^{-\langle\kappa - \kappa_0\rangle/\varepsilon_f},\ \omega_{\max}\right),\qquad
   \boldsymbol{\tau} = (1-\omega)\,\boldsymbol{\tau}_{\rm eff}.

:math:`m = 1` is the classical implicit gradient model; :math:`m > 1` (over-nonlocal) limits the spreading of the
damage zone at large damage. The internal length :math:`l` is that of the damage process, set by the void spacing (of
the order of 0.1 to 1 mm in structural metals); it is not the much smaller length of the dislocation-based size
effects of strain gradient plasticity, which the model does not describe.

**Return mapping.** Newton's method solves the flow rule, the hardening law, the consistency condition :math:`f = 0`
and the update of :math:`\alpha_D` for :math:`\{\boldsymbol{F}^{\rm e}, \alpha, \Delta\lambda, \alpha_D\}`, from
the radial return of the linearized (Hencky) problem. The Jacobian is computed by the complex step, and the
algorithmic tangents, including :math:`\partial L/\partial\boldsymbol{F}` through the triaxiality, follow from the
same Jacobian by the implicit function theorem. The exponential map is evaluated by scaling and squaring
(``FlowIntegration::exponentialMapScalingAndSquaring``), so that plastic increments of order one are integrated in
one step.

The dissipation is cumulative: the incoming value is incremented by
:math:`(1-\omega)\,\sigma_y\,\Delta\lambda + \Psi_{\rm eff}\,\Delta\omega`.

**Limitations.** The damage does not depend on the Lode angle (shear failure at low triaxiality, Bao & Wierzbicki
2004), there is no cut-off below a negative triaxiality, and the weight grows exponentially with :math:`\eta`: a
nearly hydrostatic tension state that yields (a far-off iterate of a global Newton scheme) may make the return
mapping fail, which raises ``StressUpdateFailed`` for a cutback. The damage acts on the whole stress, also in
compression.

Material parameters
-------------------

.. list-table::
   :header-rows: 1

   * - Index
     - Symbol
     - Description
   * - 0
     - :math:`K`
     - bulk modulus
   * - 1
     - :math:`G`
     - shear modulus
   * - 2
     - :math:`f_y`
     - initial yield stress
   * - 3
     - :math:`f_{y,\infty}`
     - saturated yield stress of the Voce hardening, :math:`f_{y,\infty} \ge f_y`
   * - 4
     - :math:`\delta`
     - saturation rate of the Voce hardening, :math:`\delta \ge 0`
   * - 5
     - :math:`H`
     - linear hardening modulus, :math:`H \ge 0`
   * - 6
     - :math:`c`
     - triaxiality sensitivity of the damage, :math:`c \ge 0` (Rice & Tracey: 1.5)
   * - 7
     - :math:`\kappa_0`
     - damage threshold, :math:`\kappa_0 \ge 0`
   * - 8
     - :math:`\varepsilon_f`
     - softening modulus of the damage, :math:`\varepsilon_f > 0`
   * - 9
     - :math:`\omega_{\max}`
     - maximum damage, :math:`0 \le \omega_{\max} < 1`
   * - 10
     - :math:`l`
     - nonlocal radius, :math:`l > 0`
   * - 11
     - :math:`m`
     - weighting of the nonlocal measure, :math:`m \ge 0` (:math:`m > 1`: over-nonlocal)
   * - 12
     - :math:`\rho`
     - density (optional)

State variables: ``Fp`` (9), ``alphaP`` (the equivalent plastic strain), ``alphaD`` (the local damage variable),
``kappa``, ``omega``. The plastic deformation gradient must be initialized to the identity by
``initializeYourself`` — in EdelweissFE with ``>>initializematerial`` in the step.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::GradientEnhancedFiniteStrainDuctileDamage
   :allow-dot-graphs:
