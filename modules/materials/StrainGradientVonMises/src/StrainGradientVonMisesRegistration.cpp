#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/StrainGradientVonMises.h"

namespace {
  using namespace Marmot::Materials;

  const static bool registered = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory::registerMaterial<
    StrainGradientVonMises >( "STRAINGRADIENTVONMISES" );

} // namespace
