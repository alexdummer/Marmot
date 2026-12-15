#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/StrainGradientHyperelasticity.h"

namespace {
  using namespace Marmot::Materials;

  const static bool registered = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory::registerMaterial<
    StrainGradientHyperelasticity >( "STRAINGRADIENTHYPERELASTICITY" );

} // namespace
