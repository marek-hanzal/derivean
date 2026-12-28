#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/EvaluateBiogenicCarbonateCalcification.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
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
inline constexpr double shallowCarbonateShelfPreferenceMultiplier = 3.5;

struct CarbonateDepositionWeights {
    double totalWeight = 0.0;
    double biogenicFraction = 0.0;
};

[[nodiscard]] inline double sumSpatialCarbonateDeterministic(const planetColumns::PlanetColumns& columns,
                                                             std::size_t chunkSize, core::WorkQueue* workQueue) {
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

[[nodiscard]] inline CarbonateDepositionWeights evaluateCarbonateDepositionWeights(
    const planetColumns::PlanetColumns& columns, std::size_t index, double area, int tier) noexcept {
    if (tier == 2) {
        return CarbonateDepositionWeights{.totalWeight = area, .biogenicFraction = 0.0};
    }
    const double waterMass = columns.waterMassKilograms[index];
    const double surfaceTemperature = columns.surfaceTemperatureKelvin[index];
    if (!(waterMass > 0.0) ||
        planetColumns::hasSurfaceAccessiblePercolatingMelt(surfaceTemperature, columns.surfaceLiquidFraction[index],
                                                           columns.lithosphereThicknessMeters[index]) ||
        surfaceTemperature >= waterCriticalPointTemperatureKelvin) {
        return CarbonateDepositionWeights{};
    }
    const double waterDepth = waterMass / (area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
    if (tier == 1) {
        const double depthWeight = 1.0 / (1.0 + waterDepth / 1'000.0);
        const double warmthWeight = 0.1 + 0.9 * math::evaluateSmoothStep(271.35, 295.0, surfaceTemperature);
        return CarbonateDepositionWeights{.totalWeight = area * depthWeight * warmthWeight, .biogenicFraction = 0.0};
    }
    const double fineThickness = columns.fineSiliciclasticMassKilograms[index] /
                                 (area * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter);
    double shallowWeight = 0.0;
    if (waterDepth > 0.0 && waterDepth <= shallowCarbonateShelfMaximumDepthMeters &&
        surfaceTemperature > shallowCarbonateShelfWarmthLowerTemperatureKelvin) {
        const double depthPreference =
            1.0 - 0.75 * math::evaluateSmoothStep(80.0, shallowCarbonateShelfMaximumDepthMeters, waterDepth);
        const double warmthFactor =
            math::evaluateSmoothStep(shallowCarbonateShelfWarmthLowerTemperatureKelvin,
                                     shallowCarbonateShelfWarmthUpperTemperatureKelvin, surfaceTemperature);
        const double mudClearance = 1.0 / (1.0 + fineThickness / shallowCarbonateShelfMudPenaltyThicknessMeters);
        shallowWeight = shallowCarbonateShelfPreferenceMultiplier * depthPreference * warmthFactor * mudClearance;
    }
    double pelagicWeight = 0.0;
    if (waterDepth > 0.0 && waterDepth <= pelagicCarbonateCompensationDepthMeters &&
        surfaceTemperature > pelagicCarbonateLowerTemperatureKelvin) {
        const double lysoclineRetention =
            1.0 - math::evaluateSmoothStep(pelagicCarbonateLysoclineDepthMeters,
                                           pelagicCarbonateCompensationDepthMeters, waterDepth);
        const double pelagicWarmth = math::evaluateSmoothStep(
            pelagicCarbonateLowerTemperatureKelvin, pelagicCarbonateUpperTemperatureKelvin, surfaceTemperature);
        pelagicWeight = pelagicCarbonateWeightMultiplier * lysoclineRetention * pelagicWarmth;
    }
    if (!columns.parameters.enableBiosphere) {
        return CarbonateDepositionWeights{.totalWeight = area * (shallowWeight + pelagicWeight),
                                          .biogenicFraction = 0.0};
    }
    const double iceFraction =
        index < columns.surfaceIceFraction.size() ? std::clamp(columns.surfaceIceFraction[index], 0.0, 1.0) : 0.0;
    const double oxygenPressure =
        columns.parameters.enableAtmosphere ? std::max(0.0, columns.atmosphere.oxygenPartialPressurePascals) : 0.0;
    const double carbonDioxidePressure = columns.parameters.enableAtmosphere
                                             ? std::max(0.0, columns.atmosphere.carbonDioxidePartialPressurePascals)
                                             : 0.0;
    const double biogenicReefWeight = evaluateBiogenicReefDepositionWeight(
        waterDepth, surfaceTemperature, iceFraction, fineThickness, oxygenPressure, carbonDioxidePressure);
    const double biogenicPelagicWeight = evaluateBiogenicPelagicCalcifierWeight(
        waterDepth, surfaceTemperature, iceFraction, oxygenPressure, carbonDioxidePressure);
    const double biogenicWeight = biogenicReefWeight + biogenicPelagicWeight;
    if (!(biogenicWeight > 0.0)) {
        return CarbonateDepositionWeights{.totalWeight = area * (shallowWeight + pelagicWeight),
                                          .biogenicFraction = 0.0};
    }
    const double combinedWeight = shallowWeight + pelagicWeight + biogenicWeight;
    return CarbonateDepositionWeights{
        .totalWeight = area * combinedWeight,
        .biogenicFraction = std::clamp(biogenicWeight / combinedWeight, 0.0, 1.0),
    };
}

// Multi-tier physical carbonate withdrawal weighting:
//  - Subduction (preferSubduction): Tier 0 strictly drains active subducting columns (slabPullLoad > 0 or
//    slabPullForce > 0); Tier 1 drains wet oceanic crust if subducting columns are exhausted; Tier 2 falls back to any
//    remaining carbonate reservoir.
//  - Thermal decarbonation (preferThermal): Tier 0 drains hot/molten columns (> 773 K or molten); Tier 1+ falls back.
//  - Neutral: uniform proportional withdrawal across all carbonate-bearing columns.
[[nodiscard]] inline double evaluateCarbonateWithdrawalWeight(const planetColumns::PlanetColumns& columns,
                                                              std::size_t index, int tier, bool preferSubduction,
                                                              bool preferThermal) noexcept {
    const double available = columns.crustCarbonateCarbonDioxideMassKilograms[index];
    if (!(available > 0.0)) {
        return 0.0;
    }
    if (tier >= 2 || (!preferSubduction && !preferThermal)) {
        return available;
    }
    if (preferSubduction) {
        const double slabLoad = std::max(0.0, columns.slabPullLoadKilogramsPerSquareMeter[index]);
        const double slabForce = std::max(0.0, columns.slabPullForceNewtonsPerMeter[index]);
        const double damage = std::clamp(columns.brittleDamage[index], 0.0, 1.0);
        const bool isOceanicOrThinMargin = columns.felsicThicknessMeters[index] < 12'000.0;
        if (tier == 0) {
            if (slabLoad > 0.0 || slabForce > 0.0) {
                return available * (1.0 + slabLoad / 5.0e5 + slabForce / 1.0e12);
            }
            if (isOceanicOrThinMargin && damage > 0.10) {
                return available * (0.25 + 1.5 * damage);
            }
            return 0.0;
        }
        const bool isOceanicCrust = columns.waterMassKilograms[index] > 0.0 && isOceanicOrThinMargin;
        if (!isOceanicCrust) {
            return 0.0;
        }
        return available * (0.25 + 2.0 * damage);
    }
    if (tier == 0) {
        const double peakTemperature =
            std::max(columns.surfaceTemperatureKelvin[index], columns.crustTemperatureKelvin[index]);
        const double thermalWeight =
            math::evaluateSmoothStep(773.0, 1200.0, peakTemperature) + 2.0 * columns.surfaceLiquidFraction[index];
        return thermalWeight > 0.0 ? (available * thermalWeight) : 0.0;
    }
    return available;
}

} // namespace derivean::simulation::columnAtmosphere::detail
