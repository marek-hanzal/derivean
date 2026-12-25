#pragma once

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnBiosphere {

// Continuous structural plant traits derived purely from biomass carbon density [kg C/m^2] (zero biome enums).
struct ColumnVegetationTraits {
    double biomassCarbonDensityKilogramsPerSquareMeter = 0.0;
    double leafAreaIndex = 0.0;
    double canopyCoverFraction = 0.0;
    double woodyFraction = 0.0;
    double rootCohesionFraction = 0.0;
};

// Evaluates continuous LAI, Monsi & Saeki (1953/2005) Beer-Lambert canopy cover, woody fraction, and root cohesion
// strictly from living terrestrial organic carbon density [kg C/m^2].
[[nodiscard]] inline ColumnVegetationTraits evaluateColumnVegetationTraits(
    double biomassCarbonDensityKilogramsPerSquareMeter) noexcept {
    if (!std::isfinite(biomassCarbonDensityKilogramsPerSquareMeter) ||
        !(biomassCarbonDensityKilogramsPerSquareMeter > 0.0)) {
        return {};
    }
    const double density = std::max(0.0, biomassCarbonDensityKilogramsPerSquareMeter);
    const double leafAreaIndex =
        maximumLeafAreaIndex * (1.0 - std::exp(-density / leafAreaIndexBiomassScaleKilogramsPerSquareMeter));
    const double canopyCoverFraction = 1.0 - std::exp(-canopyBeerLambertExtinctionCoefficient * leafAreaIndex);
    const double woodyFraction = math::evaluateSmoothStep(woodyTransitionLowerBiomassKilogramsPerSquareMeter,
                                                          woodyTransitionUpperBiomassKilogramsPerSquareMeter, density);
    const double rootCohesionFraction = 1.0 - std::exp(-density / rootCohesionBiomassScaleKilogramsPerSquareMeter);
    return ColumnVegetationTraits{
        .biomassCarbonDensityKilogramsPerSquareMeter = density,
        .leafAreaIndex = std::clamp(leafAreaIndex, 0.0, maximumLeafAreaIndex),
        .canopyCoverFraction = std::clamp(canopyCoverFraction, 0.0, 1.0),
        .woodyFraction = std::clamp(woodyFraction, 0.0, 1.0),
        .rootCohesionFraction = std::clamp(rootCohesionFraction, 0.0, 1.0),
    };
}

[[nodiscard]] inline double computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(
    const planetColumns::PlanetColumns& columns, std::size_t columnIndex) noexcept {
    if (!columns.grid || columnIndex >= columns.vegetationCarbonMassKilograms.size() ||
        columnIndex >= columns.grid->cellAreasSquareMeters.size()) {
        return 0.0;
    }
    const double area = columns.grid->cellAreasSquareMeters[columnIndex];
    const double carbonMass = columns.vegetationCarbonMassKilograms[columnIndex];
    if (!std::isfinite(area) || !(area > 0.0) || !std::isfinite(carbonMass) || !(carbonMass > 0.0)) {
        return 0.0;
    }
    return carbonMass / area;
}

[[nodiscard]] inline double computeColumnSoilThicknessMeters(const planetColumns::PlanetColumns& columns,
                                                             std::size_t columnIndex) noexcept {
    if (!columns.grid || columnIndex >= columns.soilRegolithMassKilograms.size() ||
        columnIndex >= columns.grid->cellAreasSquareMeters.size()) {
        return 0.0;
    }
    const double area = columns.grid->cellAreasSquareMeters[columnIndex];
    const double soilMass = columns.soilRegolithMassKilograms[columnIndex];
    if (!std::isfinite(area) || !(area > 0.0) || !std::isfinite(soilMass) || !(soilMass > 0.0)) {
        return 0.0;
    }
    return soilMass / (area * soilRegolithDensityKilogramsPerCubicMeter);
}

// GEOCARB biotic silicate weathering multiplier (Schwartzman & Volk 1989; Berner 2004; docs/credits.md): exact 1.0
// when !enableBiosphere, 0.25 on bare abiotic continents (B = 0), rising smoothly by 4x to 1.0 on vegetated continents.
[[nodiscard]] inline double evaluateGeocarbBioticWeatheringMultiplier(double meanContinentalBioticActivity,
                                                                      bool enableBiosphere) noexcept {
    if (!enableBiosphere) {
        return 1.0;
    }
    const double clampedActivity =
        std::isfinite(meanContinentalBioticActivity) ? std::clamp(meanContinentalBioticActivity, 0.0, 1.0) : 0.0;
    const double normalization = 1.0 - std::exp(-1.0 / continentalBioticWeatheringSaturationScale);
    const double saturatedFactor =
        (1.0 - std::exp(-clampedActivity / continentalBioticWeatheringSaturationScale)) / normalization;
    return abioticContinentalWeatheringBaselineFraction +
           (1.0 - abioticContinentalWeatheringBaselineFraction) * std::clamp(saturatedFactor, 0.0, 1.0);
}

// Stomatal evapotranspiration recycling fraction rho_ET in [0, 0.42] over unfrozen vegetated land (van der Ent et al.
// 2010; Spracklen et al. 2012; docs/credits.md), preserving strict M-matrix diagonal dominance (1 - rho_ET >= 0.58).
[[nodiscard]] inline double evaluateStomatalEvapotranspirationRecyclingFraction(
    double biomassCarbonDensityKilogramsPerSquareMeter, double surfaceTemperatureKelvin, bool isSubmerged) noexcept {
    if (isSubmerged || !std::isfinite(biomassCarbonDensityKilogramsPerSquareMeter) ||
        !(biomassCarbonDensityKilogramsPerSquareMeter > 0.0) || !std::isfinite(surfaceTemperatureKelvin)) {
        return 0.0;
    }
    const ColumnVegetationTraits traits = evaluateColumnVegetationTraits(biomassCarbonDensityKilogramsPerSquareMeter);
    const double thermalGate = math::evaluateSmoothStep(stomatalRecyclingFreezingLowerKelvin,
                                                        stomatalRecyclingWarmUpperKelvin, surfaceTemperatureKelvin);
    return maximumStomatalEvapotranspirationRecyclingFraction * traits.canopyCoverFraction * thermalGate;
}

} // namespace derivean::simulation::columnBiosphere
