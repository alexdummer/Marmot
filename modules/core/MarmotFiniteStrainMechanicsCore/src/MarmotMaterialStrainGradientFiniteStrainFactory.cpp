#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotJournal.h"
#include <stdexcept>

namespace Marmot::Registry {

  Marmot::Materials::MaterialStrainGradientFiniteStrain* MaterialStrainGradientFiniteStrainFactory::createMaterial(
    const std::string& materialName,
    const double*      materialProperties,
    int                nMaterialProperties,
    int                materialNumber )
  {
    auto& map = materialFactoryFunctionByName();
    auto  it  = map.find( materialName );
    if ( it == map.end() ) {
      std::string reg = " Registered materials are: ";
      for ( const auto& pair : map ) {
        reg += pair.first + ", ";
      }
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": strain gradient "
                                   << "material " << materialName << " not registered!" << reg );
    }

    return it->second( materialProperties, nMaterialProperties, materialNumber );
  }

  MaterialStrainGradientFiniteStrainFactory::MaterialFactoryMap& MaterialStrainGradientFiniteStrainFactory::
    materialFactoryFunctionByName()
  {
    static MaterialFactoryMap map;
    return map;
  }

} // namespace Marmot::Registry
