#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "surface-relief/fn/InternalLogarithmicDiagnosticLayer.hpp"

#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceExplorer {

DiagnosticSurfaceLayerData buildSoilThicknessDiagnosticLayer(const simulation::planetColumns::PlanetColumns* columns,
                                                             std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return detail::buildLogarithmicNonNegativeLayer("Soil thickness", "m", {},
                                                        ScalarDiagnosticPalette::SoilThickness);
    }
    std::vector<double> soilThicknessesMeters(cellCount, 0.0);
    if (columns != nullptr && columns->grid && columns->soilRegolithMassKilograms.size() == cellCount &&
        columns->grid->cellAreasSquareMeters.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double thicknessMeters =
                simulation::columnBiosphere::computeColumnSoilThicknessMeters(*columns, cellIndex);
            if (std::isfinite(thicknessMeters) && thicknessMeters > 0.0) {
                soilThicknessesMeters[cellIndex] = thicknessMeters;
            }
        }
    }
    return detail::buildLogarithmicNonNegativeLayer("Soil thickness", "m", soilThicknessesMeters,
                                                    ScalarDiagnosticPalette::SoilThickness);
}

DiagnosticSurfaceLayerData buildVegetationBiomassDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return detail::buildLogarithmicNonNegativeLayer("Vegetation biomass", "kg C/m^2", {},
                                                        ScalarDiagnosticPalette::VegetationBiomass);
    }
    std::vector<double> biomassDensitiesKilogramsPerSquareMeter(cellCount, 0.0);
    if (columns != nullptr && columns->grid && columns->vegetationCarbonMassKilograms.size() == cellCount &&
        columns->grid->cellAreasSquareMeters.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double density =
                simulation::columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(*columns,
                                                                                                         cellIndex);
            if (std::isfinite(density) && density > 0.0) {
                biomassDensitiesKilogramsPerSquareMeter[cellIndex] = density;
            }
        }
    }
    return detail::buildLogarithmicNonNegativeLayer("Vegetation biomass", "kg C/m^2",
                                                    biomassDensitiesKilogramsPerSquareMeter,
                                                    ScalarDiagnosticPalette::VegetationBiomass);
}

} // namespace derivean::engine::surfaceExplorer
