#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail {

// Evaluates continuous non-phase solidified-basalt cooling-plate retention [0, 1].
// Young volcanic basalt (< 150 Myr) and airless/hyper-arid unweathered basalt preserve flood-basalt cooling joints,
// while old (> 500 Myr) weathered atmosphere+water surfaces smoothly bury polygonal cooling joints toward 0.0 under
// regolith, soil, and erosion without an immortal floor.
[[nodiscard]] inline float computeSolidifiedBasaltCrustRetention(
    double basaltMassKilograms, double felsicSilicateFraction, double impactFluencePerSquareKilometer,
    double brittleDamage, double crustAgeSeconds, bool hasAtmosphere, double surfacePressurePascals,
    bool hasSurfaceHydrosphere, double localPrecipitationMetersPerSecond, double waterDepthMeters) noexcept {
    if (!(basaltMassKilograms > 0.0)) {
        return 0.0f;
    }
    const double basaltCompositionWeight = 1.0 - magmaCrustSmoothRamp(felsicSilicateFraction, 0.15, 0.55);
    if (!(basaltCompositionWeight > 1.0e-5)) {
        return 0.0f;
    }

    constexpr double youngBasaltWeatheringStartSeconds = 150.0e6 * simulation::chronology::secondsPerJulianYear;
    constexpr double matureBasaltWeatheringCompleteSeconds = 500.0e6 * simulation::chronology::secondsPerJulianYear;
    constexpr double hyperAridPrecipitationFloorMetersPerSecond = 0.005 / simulation::chronology::secondsPerJulianYear;
    constexpr double weatheredPrecipitationFullMetersPerSecond = 0.10 / simulation::chronology::secondsPerJulianYear;

    const double atmosphericWeatheringCoupling =
        hasAtmosphere ? magmaCrustSmoothRamp(surfacePressurePascals, 1'000.0, 20'000.0) : 0.0;
    const double localHydrologicCoupling =
        hasSurfaceHydrosphere ? std::max(waterDepthMeters > 0.0 ? 1.0 : 0.0,
                                         magmaCrustSmoothRamp(localPrecipitationMetersPerSecond,
                                                              hyperAridPrecipitationFloorMetersPerSecond,
                                                              weatheredPrecipitationFullMetersPerSecond))
                              : 0.0;
    const double climateWeatheringIntensity = atmosphericWeatheringCoupling * localHydrologicCoupling;
    const double ageWeatheringProgress = (std::isfinite(crustAgeSeconds) && crustAgeSeconds >= 0.0)
                                             ? magmaCrustSmoothRamp(crustAgeSeconds, youngBasaltWeatheringStartSeconds,
                                                                    matureBasaltWeatheringCompleteSeconds)
                                             : 0.0;
    const double weatheringRetention = 1.0 - ageWeatheringProgress * climateWeatheringIntensity;
    const double unweatheredRegolithFloor = 0.35 * (1.0 - climateWeatheringIntensity);
    const double impactRegolithDecay = std::exp(-std::max(0.0, impactFluencePerSquareKilometer) / 0.35);
    const double regolithRetention = unweatheredRegolithFloor + (1.0 - unweatheredRegolithFloor) * impactRegolithDecay;
    const double intactFabricRetention = 1.0 - 0.30 * std::clamp(brittleDamage, 0.0, 1.0);
    return static_cast<float>(std::clamp(
        basaltCompositionWeight * weatheringRetention * regolithRetention * intactFabricRetention, 0.0, 1.0));
}

[[nodiscard]] inline bool populateSolidifiedBasaltCrustWeights(const simulation::planetColumns::PlanetColumns& columns,
                                                               std::size_t chunkSize, core::WorkQueue* workQueue,
                                                               PlanetarySurfaceRelief& reliefInOut) {
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkCount = simulation::planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    simulation::planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkHasBasaltBuffer(chunkCount);
    std::uint8_t* chunkHasBasalt = chunkHasBasaltBuffer.data();

    const bool hasColumnImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;
    const bool hasCrustAge = columns.crustAgeSeconds.size() == cellCount;
    const bool hasPrecipitation =
        reliefInOut.processFields.drainage.grossPrecipitationMetersPerSecond.size() == cellCount;
    const bool hasAtmosphere = reliefInOut.processFields.valid ? reliefInOut.processFields.hasAtmosphere
                                                               : (columns.parameters.enableAtmosphere &&
                                                                  columns.atmosphere.surfacePressurePascals > 0.0);
    const bool hasSurfaceHydrosphere = reliefInOut.processFields.valid ? reliefInOut.processFields.hasSurfaceHydrosphere
                                                                       : reliefInOut.hasAuthoritativeSurfaceWater;
    const double surfacePressurePascals = columns.atmosphere.surfacePressurePascals;
    const double moltenPercolationOnset =
        std::max(0.0, simulation::planetColumns::crustMeltPercolationThreshold - 0.02);

    simulation::planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localAnySolidifiedBasalt = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto columnIndex = static_cast<std::uint32_t>(index);
                const auto bulkCrust =
                    simulation::planetColumns::computeColumnCrustBulkProperties(columns, columnIndex);
                const double impactFluence =
                    hasColumnImpactFluence
                        ? std::max(0.0, static_cast<double>(
                                            columns.impactCraters.cellImpactFluencePerSquareKilometer[columnIndex]))
                        : 0.0;
                const double crustAgeSeconds = hasCrustAge ? columns.crustAgeSeconds[columnIndex] : 0.0;
                const double localPrecipitation =
                    hasPrecipitation
                        ? std::max(
                              0.0,
                              static_cast<double>(
                                  reliefInOut.processFields.drainage.grossPrecipitationMetersPerSecond[columnIndex]))
                        : 0.0;
                const double waterDepthMeters =
                    std::max(0.0, static_cast<double>(reliefInOut.hydrosphere.cellWaterDepthMeters[columnIndex]));
                const float solidifiedRetention = computeSolidifiedBasaltCrustRetention(
                    columns.basaltMassKilograms[columnIndex], bulkCrust.felsicSilicateFraction, impactFluence,
                    columns.brittleDamage[columnIndex], crustAgeSeconds, hasAtmosphere, surfacePressurePascals,
                    hasSurfaceHydrosphere, localPrecipitation, waterDepthMeters);
                reliefInOut.cellSolidifiedBasaltCrustWeight[columnIndex] = solidifiedRetention;
                if (solidifiedRetention > 1.0e-4f &&
                    static_cast<double>(reliefInOut.cellLiquidMassFractions[columnIndex]) < moltenPercolationOnset) {
                    localAnySolidifiedBasalt = 1U;
                }
            }
            chunkHasBasalt[chunkIndex] = localAnySolidifiedBasalt;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkHasBasalt[chunkIndex] != 0U) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceExplorer::detail
