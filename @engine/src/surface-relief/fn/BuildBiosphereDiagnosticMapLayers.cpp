#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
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

DiagnosticSurfaceLayerData buildBiogenicCarbonateDiagnosticLayer(
    const simulation::planetColumns::PlanetColumns* columns, std::uint32_t cellCount) {
    if (cellCount == 0U) {
        return detail::buildLogarithmicNonNegativeLayer("Biogenic carbonate", "m", {},
                                                        ScalarDiagnosticPalette::BiogenicCarbonate);
    }
    std::vector<double> biogenicCarbonateThicknessesMeters(cellCount, 0.0);
    if (columns != nullptr && columns->grid &&
        columns->biogenicCarbonateCarbonDioxideMassKilograms.size() == cellCount &&
        columns->grid->cellAreasSquareMeters.size() == cellCount) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double thicknessMeters = simulation::planetColumns::computeColumnBiogenicCarbonateThicknessMeters(
                *columns, cellIndex, columns->grid->cellAreasSquareMeters[cellIndex]);
            if (std::isfinite(thicknessMeters) && thicknessMeters > 0.0) {
                biogenicCarbonateThicknessesMeters[cellIndex] = thicknessMeters;
            }
        }
    }
    return detail::buildLogarithmicNonNegativeLayer("Biogenic carbonate", "m", biogenicCarbonateThicknessesMeters,
                                                    ScalarDiagnosticPalette::BiogenicCarbonate);
}

} // namespace derivean::engine::surfaceExplorer
