#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::columnAtmosphere::detail {

inline constexpr double shallowCarbonateShelfMaximumDepthMeters = 250.0;
inline constexpr double shallowCarbonateShelfWarmthLowerTemperatureKelvin = 278.0;
inline constexpr double shallowCarbonateShelfWarmthUpperTemperatureKelvin = 295.0;
inline constexpr double shallowCarbonateShelfMudPenaltyThicknessMeters = 500.0;

[[nodiscard]] inline double sumSpatialCarbonateDeterministic(const planetColumns::PlanetColumns& columns,
                                                             std::size_t chunkSize,
                                                             core::WorkQueue* workQueue) noexcept {
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSums(chunkCount, 0.0);
    double* chunkSumsPointer = chunkSums.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                world::accumulate(localSum, columns.crustCarbonateCarbonDioxideMassKilograms[index]);
            }
            chunkSumsPointer[chunkIndex] = world::combined(localSum);
        });
    return planetColumns::sumDeterministicChunkTotals(chunkSums.span());
}

[[nodiscard]] inline double evaluateCarbonateDepositionWeight(const planetColumns::PlanetColumns& columns,
                                                              std::size_t index, double area, int tier) noexcept {
    if (tier == 2) {
        return area;
    }
    const double waterMass = columns.waterMassKilograms[index];
    const double surfaceTemperature = columns.surfaceTemperatureKelvin[index];
    if (!(waterMass > 0.0) || columns.surfaceLiquidFraction[index] > planetColumns::crustMeltPercolationThreshold ||
        surfaceTemperature >= waterCriticalPointTemperatureKelvin) {
        return 0.0;
    }
    const double waterDepth = waterMass / (area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
    if (tier == 1) {
        const double depthWeight = 1.0 / (1.0 + waterDepth / 1'000.0);
        const double warmthWeight = 0.1 + 0.9 * math::evaluateSmoothStep(271.35, 295.0, surfaceTemperature);
        return area * depthWeight * warmthWeight;
    }
    if (!(waterDepth > 0.0 && waterDepth <= shallowCarbonateShelfMaximumDepthMeters) ||
        surfaceTemperature <= shallowCarbonateShelfWarmthLowerTemperatureKelvin) {
        return 0.0;
    }
    const double depthPreference =
        1.0 - 0.75 * math::evaluateSmoothStep(80.0, shallowCarbonateShelfMaximumDepthMeters, waterDepth);
    const double warmthFactor =
        math::evaluateSmoothStep(shallowCarbonateShelfWarmthLowerTemperatureKelvin,
                                 shallowCarbonateShelfWarmthUpperTemperatureKelvin, surfaceTemperature);
    const double fineThickness = columns.fineSiliciclasticMassKilograms[index] /
                                 (area * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter);
    const double mudClearance = 1.0 / (1.0 + fineThickness / shallowCarbonateShelfMudPenaltyThicknessMeters);
    return area * depthPreference * warmthFactor * mudClearance;
}

[[nodiscard]] inline double evaluateCarbonateWithdrawalWeight(const planetColumns::PlanetColumns& columns,
                                                              std::size_t index, bool usePreference,
                                                              bool preferSubduction) noexcept {
    const double available = columns.crustCarbonateCarbonDioxideMassKilograms[index];
    if (!(available > 0.0)) {
        return 0.0;
    }
    if (!usePreference) {
        return available;
    }
    if (preferSubduction) {
        const double slab = columns.slabPullLoadKilogramsPerSquareMeter[index] > 0.0
                                ? (1.0 + columns.slabPullLoadKilogramsPerSquareMeter[index] / 5.0e5)
                                : 0.0;
        const double oceanic =
            (columns.waterMassKilograms[index] > 0.0 && columns.felsicThicknessMeters[index] < 12'000.0) ? 1.0 : 0.05;
        return available * oceanic * (0.25 + 2.0 * std::clamp(columns.brittleDamage[index], 0.0, 1.0) + slab);
    }
    const double peakTemperature =
        std::max(columns.surfaceTemperatureKelvin[index], columns.crustTemperatureKelvin[index]);
    return available * (0.01 + math::evaluateSmoothStep(773.0, 1200.0, peakTemperature) +
                        2.0 * columns.surfaceLiquidFraction[index]);
}

} // namespace derivean::simulation::columnAtmosphere::detail
