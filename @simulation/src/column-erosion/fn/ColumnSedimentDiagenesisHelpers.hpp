#pragma once

#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnErosion::detail {

inline void decayColumnVolcanicEdificesHydrologically(
    planetColumns::PlanetColumns& columns, std::size_t index, double cellArea, double durationSeconds,
    const columnHydrosphere::HydrosphereErosionClimateContext& climate) noexcept {
    if (index >= climate.grossPrecipitationMetersPerSecond.size() ||
        (!(columns.felsicVolcanicEdificeThicknessMeters[index] > 0.0) &&
         !(columns.maficVolcanicEdificeThicknessMeters[index] > 0.0))) {
        return;
    }
    const double cellWaterDepthMeters = std::max(0.0, columns.waterMassKilograms[index]) /
                                        (cellArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
    const double subaerialFactor =
        1.0 - math::evaluateSmoothStep(0.0, volcanicEdificeSubaerialSubmergenceDepthMeters, cellWaterDepthMeters);
    const double liquidClimateFactor = math::evaluateSmoothStep(volcanicEdificeLiquidClimateLowerTemperatureKelvin,
                                                                volcanicEdificeLiquidClimateUpperTemperatureKelvin,
                                                                columns.surfaceTemperatureKelvin[index]);
    const double rawPrecipitation = climate.grossPrecipitationMetersPerSecond[index];
    const double localPrecipitation = std::isfinite(rawPrecipitation) ? std::max(0.0, rawPrecipitation) : 0.0;
    const double localHydrologicIntensity =
        std::clamp(localPrecipitation / volcanicEdificeReferencePrecipitationMetersPerSecond, 0.0,
                   volcanicEdificeMaximumHydrologicIntensityFactor) *
        liquidClimateFactor * subaerialFactor;
    if (!(localHydrologicIntensity > 0.0)) {
        return;
    }
    const double effectiveDurationSeconds = localHydrologicIntensity * durationSeconds;
    if (columns.felsicVolcanicEdificeThicknessMeters[index] > 0.0) {
        const double decayedFelsic =
            columns.felsicVolcanicEdificeThicknessMeters[index] *
            std::exp(-std::min(effectiveDurationSeconds / felsicVolcanicEdificeTopographicDecayTimescaleSeconds, 60.0));
        columns.felsicVolcanicEdificeThicknessMeters[index] =
            decayedFelsic >= volcanicEdificeTopographicDecayZeroSnapMeters ? decayedFelsic : 0.0;
    }
    if (columns.maficVolcanicEdificeThicknessMeters[index] > 0.0) {
        const double decayedMafic =
            columns.maficVolcanicEdificeThicknessMeters[index] *
            std::exp(-std::min(effectiveDurationSeconds / maficVolcanicEdificeTopographicDecayTimescaleSeconds, 60.0));
        columns.maficVolcanicEdificeThicknessMeters[index] =
            decayedMafic >= volcanicEdificeTopographicDecayZeroSnapMeters ? decayedMafic : 0.0;
    }
}

inline void refreshCrustTemperatureAfterSilicaCementation(planetColumns::PlanetColumns& columns,
                                                          std::size_t columnIndex) noexcept {
    const double crustMass = columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                             columns.surfaceIronMassKilograms[columnIndex];
    if (!(crustMass > 0.0)) {
        return;
    }
    const double felsicFraction = std::clamp(columns.felsicMassKilograms[columnIndex] / crustMass, 0.0, 1.0);
    const double ironFraction = std::clamp(columns.surfaceIronMassKilograms[columnIndex] / crustMass, 0.0, 1.0);
    const auto thermal = planetColumns::invertCrustSpecificEnthalpy(
        std::max(0.0, columns.crustInternalEnergyJoules[columnIndex]) / crustMass, felsicFraction, ironFraction);
    columns.crustTemperatureKelvin[columnIndex] = std::max(thermal.temperatureKelvin, 1.0);
    columns.surfaceLiquidFraction[columnIndex] = thermal.liquidFraction;
}

} // namespace derivean::simulation::columnErosion::detail
