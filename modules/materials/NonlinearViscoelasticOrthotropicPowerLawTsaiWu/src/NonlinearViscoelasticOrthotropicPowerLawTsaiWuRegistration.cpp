#include "Marmot/MarmotMaterialHypoElasticFactory.h"
#include "Marmot/NonlinearViscoelasticOrthotropicPowerLawTsaiWu.h"

namespace {
  using namespace Marmot::Materials;

  const static bool NonlinearViscoelasticOrthotropicPowerLawTsaiWuIsRegistered = Marmot::Registry::
    MaterialHypoElasticFactory::registerMaterial< NonlinearViscoelasticOrthotropicPowerLawTsaiWu >(
      "NONLINEARVISCOELASTICORTHOTROPICPOWERLAWTSAIWU" );

} // namespace
