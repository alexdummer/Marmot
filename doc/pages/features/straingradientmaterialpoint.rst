Strain Gradient Material Point
==============================

Theory
------

The strain gradient material point is the carrier of the material state of the strain gradient formulation
(:doc:`straingradientelasticity`). It consumes any material of the
``Marmot::Materials::MaterialStrainGradientFiniteStrain`` interface, i.e., a material with a strain energy density
:math:`W(\boldsymbol{F}, \boldsymbol{G})` of the deformation gradient :math:`F_{iJ} = \partial x_i/\partial X_J` and of
its gradient :math:`G_{iJK} = \partial^2 x_i/\partial X_J \partial X_K`, and is hosted by a :doc:`straingradientcell`
(MPM) or owned by a :doc:`straingradientparticle` (RKPM). The general interfaces of material points and cells are
described in :doc:`meshfreecells`, those of the particles in :doc:`meshfreeparticles`.

The configurations are those of the :doc:`displacementmaterialpoint`: the undeformed configuration
:math:`\boldsymbol{X}`, the intermediate configuration :math:`\boldsymbol{Y}` (the last accepted state, in which the
hosts evaluate their shape functions) and the current configuration :math:`\boldsymbol{x}`. The host supplies the
displacement increment :math:`\Delta\boldsymbol{u}` with its first and second gradients with respect to
:math:`\boldsymbol{Y}` (``incrementDeformation``; the contributions are accumulated after ``prepareYourself`` has reset
the increment),

.. math::

   \Delta F_{iM} = \delta_{iM} + \frac{\partial \Delta u_i}{\partial Y_M}, \qquad
   \Delta G_{iMN} = \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N} .

With the accepted state :math:`\boldsymbol{F}_n`, :math:`\boldsymbol{G}_n`, the chain rule gives the total measures
with which ``computeYourself`` evaluates the material,

.. math::

   F_{iJ} = \Delta F_{iM}\,F_{n,MJ}, \qquad
   G_{iJK} = \Delta G_{iMN}\,F_{n,MJ}\,F_{n,NK} + \Delta F_{iM}\,G_{n,MJK} .

Generalized gradients and stresses
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For each displacement component :math:`i`, the first and second gradients are collected in a vector of
:math:`n_\mathrm{grad} = n_\mathrm{dim} + n_\mathrm{dim}^2` entries, the first gradient :math:`(\cdot)_{,M}` at index
:math:`M` and the second gradient :math:`(\cdot)_{,MN}` at index :math:`n_\mathrm{dim} + M\,n_\mathrm{dim} + N`. The
total measures :math:`\boldsymbol{h}_i = [F_{iJ};\, G_{iJK}]` depend linearly on the incremental ones
:math:`\boldsymbol{\gamma}_i = [\partial \Delta u_i/\partial Y_M;\, \partial^2 \Delta u_i/\partial Y_M\partial Y_N]`,
through one matrix for all components,

.. math::

   \frac{\partial \boldsymbol{h}_i}{\partial \boldsymbol{\gamma}_k} = \delta_{ik}\,\boldsymbol{B}, \qquad
   \boldsymbol{B} = \begin{bmatrix} F_{n,LJ} & 0 \\ G_{n,LJK} & F_{n,LJ}\,F_{n,MK} \end{bmatrix}
   \quad \text{(rows } J \text{ and } JK \text{, columns } L \text{ and } LM \text{)} .

The material point provides the generalized stress conjugate to :math:`\boldsymbol{\gamma}_i`, per unit undeformed
volume, and its tangent (``response``, ``tangents``),

.. math::

   \tilde{\boldsymbol{s}}_i = \boldsymbol{B}^\mathsf{T} \begin{bmatrix} P_{iJ} \\ Q_{iJK} \end{bmatrix}, \qquad
   \frac{\partial \tilde{\boldsymbol{s}}_i}{\partial \boldsymbol{\gamma}_k}
     = \boldsymbol{B}^\mathsf{T}\,
       \frac{\partial [P_{iJ};\, Q_{iJK}]}{\partial [F_{kL};\, G_{kLM}]}\, \boldsymbol{B},

with the first Piola-Kirchhoff stress :math:`P_{iJ} = \partial W/\partial F_{iJ}` and the double stress
:math:`Q_{iJK} = \partial W/\partial G_{iJK}` of the material. The internal virtual work of a host is

.. math::

   \delta W_\mathrm{int} = V_0\,\tilde{\boldsymbol{s}}_i \cdot \delta\boldsymbol{\gamma}_i ,

which is linear in the gradients of the shape functions of the host: in contrast to the formulation with the Kirchhoff
stress and spatial gradients of the :doc:`displacementmaterialpoint`, there is no geometric stiffness, and the tangent
above is the complete one.

On acceptance of the increment, :math:`\boldsymbol{u} \leftarrow \boldsymbol{u} + \Delta\boldsymbol{u}`,
:math:`\boldsymbol{F}_n \leftarrow \boldsymbol{F}` and :math:`\boldsymbol{G}_n \leftarrow \boldsymbol{G}`. The position
reported to the host (``getCoordinatesAtCenter``) is :math:`\boldsymbol{Y} = \boldsymbol{X} + \boldsymbol{u}`, the
volume (``getVolumeUndeformed``) and the density (``getDensityUndeformed``, from the material) refer to the undeformed
configuration. Velocity and acceleration are stored, but set by the host.

The state is stored with three-dimensional tensors for both dimensions. In plane strain, the in-plane components are
driven, the out-of-plane components stay at :math:`F_{33} = 1` and zero, and the in-plane parts of the response and of
the tangents of the (three-dimensional) material are passed to the host.

Registered material points
--------------------------

.. list-table::
   :header-rows: 1

   * - Name
     - Class
     - Dimension
   * - ``StrainGradient/PlaneStrain``
     - ``StrainGradientMaterialPoint<2>``
     - 2D, plane strain
   * - ``StrainGradient/3D``
     - ``StrainGradientMaterialPoint<3>``
     - 3D

State variables
---------------

The states of the material point are followed by the state variables of the material; ``getStateView`` looks up the
material point's states first and those of the material otherwise.

.. list-table::
   :header-rows: 1

   * - Name
     - Length
     - Content
   * - ``displacement``
     - 3
     - total displacement :math:`\boldsymbol{u}` of the last accepted state
   * - ``velocity``
     - 3
     - velocity
   * - ``acceleration``
     - 3
     - acceleration
   * - ``delta displacement``
     - 3
     - displacement increment :math:`\Delta\boldsymbol{u}` of the current increment
   * - ``delta deformation gradient``
     - 9
     - incremental deformation gradient :math:`\Delta\boldsymbol{F}` (row-major)
   * - ``delta second gradient``
     - 27
     - incremental second gradient :math:`\Delta G_{iMN}` at index :math:`9i + 3M + N`
   * - ``deformation gradient``
     - 9
     - deformation gradient :math:`\boldsymbol{F}_n` of the last accepted state
   * - ``second deformation gradient``
     - 27
     - second deformation gradient :math:`\boldsymbol{G}_n` of the last accepted state
   * - ``stress``
     - 9
     - first Piola-Kirchhoff stress :math:`P_{iJ}`
   * - ``double stress``
     - 27
     - double stress :math:`Q_{iJK}`
   * - ``elastic energy density``
     - 1
     - strain energy density per unit undeformed volume
   * - ``begin of material state``
     - --
     - state variables of the material

The material point has no properties of its own; the material is assigned by name and properties
(``assignMaterial``), and must be registered with the ``Marmot::Registry::MaterialStrainGradientFiniteStrainFactory``.
Initial conditions are not supported (``setInitialCondition`` throws).

Implementation
--------------

.. doxygenclass:: Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint
   :allow-dot-graphs:
