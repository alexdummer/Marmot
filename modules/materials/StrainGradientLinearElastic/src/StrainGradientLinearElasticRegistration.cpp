#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/StrainGradientLinearElastic.h"

namespace {
  using namespace Marmot::Materials;

  const static bool registered = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory::registerMaterial<
    StrainGradientLinearElastic >( "STRAINGRADIENTLINEARELASTIC" );

} // namespace
