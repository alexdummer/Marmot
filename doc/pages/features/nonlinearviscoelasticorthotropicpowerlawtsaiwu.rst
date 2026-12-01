.. _nonlinearviscoelasticorthotropicpowerlawtsaiwu:

Nonlinear Viscoelastic Orthotropic Power Law model with Tsai-Wu plasticity
==========================================================================

Theory
------

The model extends :doc:`linearviscoelasticorthotropicpowerlaw` by nonlinear creep and perfectly plastic
Tsai-Wu plasticity. The strain is split additively,

.. math::

   \boldsymbol\varepsilon = \boldsymbol\varepsilon^{\rm el} + \boldsymbol\varepsilon^{\rm ve}
   + \boldsymbol\varepsilon^{\rm p}.

**Degree of material utilization.** The Tsai-Wu criterion
:math:`\boldsymbol\sigma \cdot \mathbf P \boldsymbol\sigma + \boldsymbol q \cdot \boldsymbol\sigma = 1`,
with :math:`P_{ii} = 1/(T_i C_i)`, :math:`P_{ij} = -\tfrac{1}{2}\sqrt{P_{ii} P_{jj}}` (:math:`i \ne j \le 3`),
:math:`1/S_{ij}^2` for the shear components and :math:`q_i = 1/T_i - 1/C_i`, is written in the homogeneous form

.. math::

   \rho(\boldsymbol\sigma) = \tfrac{1}{2}\left( \boldsymbol q \cdot \boldsymbol\sigma
   + \sqrt{ (\boldsymbol q \cdot \boldsymbol\sigma)^2 + 4\, \boldsymbol\sigma \cdot \mathbf P \boldsymbol\sigma }
   \right),

which is zero for the unloaded material, one on the yield surface and proportional to the stress magnitude for a
given stress direction. Following Dummer, Neuner and Hofstetter (2022), the degree of material utilization is the
normalized yield function :math:`\mathcal U = \langle 1 + f(\boldsymbol\sigma)/|f(\boldsymbol 0)| \rangle`, which
for :math:`f = \rho - 1` is :math:`\mathcal U = \rho`. It is stored as the state variable ``utilization``.

**Nonlinear creep.** The creep strain rate of the linear model is amplified by

.. math::

   F = 1 + a_{\rm cr}\, \mathcal U^4,

i.e. :math:`\dot{\boldsymbol\varepsilon}^{\rm ve} = F\, \dot{\boldsymbol\varepsilon}^{\rm ve}_{\rm lin}`.
The exponent is 4 instead of the paper's 2: the amplification concentrates at highly utilized regions (around
dowel holes) and stays small where the material is moderately utilized.
In an increment, :math:`F` is evaluated with the stress at its beginning and multiplies the creep compliance and
the creep strain of the Kelvin chain (including the zeroth unit); the Kelvin chain itself follows the stress
history linearly. For :math:`a_{\rm cr} = 0` the model reduces to the linear one below the yield surface.

**Plasticity.** The yield function is :math:`f = \rho(\boldsymbol\sigma) - 1` (perfectly plastic) with an
associated flow rule. The return mapping is carried out with the effective viscoelastic stiffness of the increment,
:math:`\mathbb C_{\rm eff} = \mathbb C_{\rm unit} / J_{\rm eff}` with
:math:`J_{\rm eff} = 1/(s E_1) + F (J_0 + \Delta J_{\rm Kelvin})`, and the algorithmic tangent is consistent with it.

The plastic strain is stored in the material coordinate system.

Implementation
--------------

.. doxygenclass:: Marmot::Materials::NonlinearViscoelasticOrthotropicPowerLawTsaiWu
   :allow-dot-graphs:
