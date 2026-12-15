#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/StrainGradientVonMisesDamage.h"

namespace {
  using namespace Marmot::Materials;

  const static bool registered = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory::registerMaterial<
    StrainGradientVonMisesDamage >( "STRAINGRADIENTVONMISESDAMAGE" );

} // namespace
