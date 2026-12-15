#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/StrainGradientFiniteStrainVonMises.h"

namespace {
  using namespace Marmot::Materials;

  const static bool registered = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory::registerMaterial<
    StrainGradientFiniteStrainVonMises >( "STRAINGRADIENTFINITESTRAINVONMISES" );

} // namespace
