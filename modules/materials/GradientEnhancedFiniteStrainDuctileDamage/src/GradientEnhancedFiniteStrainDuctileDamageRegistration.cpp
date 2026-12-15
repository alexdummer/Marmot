#include "Marmot/GradientEnhancedFiniteStrainDuctileDamage.h"
#include "Marmot/MarmotMaterialGradientEnhancedFiniteStrainFactory.h"

namespace {
  using namespace Marmot::Materials;

  const static bool GradientEnhancedFiniteStrainDuctileDamageRegistered = Marmot::Registry::
    MaterialGradientEnhancedFiniteStrainFactory< 1 >::registerMaterial< GradientEnhancedFiniteStrainDuctileDamage >(
      "GRADIENTENHANCEDFINITESTRAINDUCTILEDAMAGE" );

} // namespace
