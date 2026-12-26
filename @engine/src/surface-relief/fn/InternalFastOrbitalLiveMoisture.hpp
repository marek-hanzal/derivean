#pragma once

#include "math/fn/Smoothstep.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/PopulateColumnLithologyProcessFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail {

struct FastOrbitalLiveSnowMoistureContext {
    bool hasAtmosphere = false;
    bool hasWarmStartPrecipitableWater = false;
    double meanWarmStartPrecipitableWater = 0.0;
    double globalVaporSupply = 0.0;
    double warmStartVaporScale = 0.0;
};

// Summarizes committed zero-PDE atmospheric water vapor and moisture-solver warm-start state once per snapshot so
// fast orbital live playback gates snowpack without fabricating snow over arid cold continental interiors.
[[nodiscard]] inline FastOrbitalLiveSnowMoistureContext computeFastOrbitalLiveSnowMoistureContext(
    const simulation::planetColumns::PlanetColumns& columns, bool hasAtmosphere, bool anySurfaceWater) noexcept {
    FastOrbitalLiveSnowMoistureContext context{};
    context.hasAtmosphere = hasAtmosphere;
    if (!hasAtmosphere || !columns.grid || columns.columnCount() == 0U) {
        return context;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double waterVaporMassKilograms = std::isfinite(columns.atmosphere.atmosphericWaterVaporMassKilograms)
                                               ? std::max(0.0, columns.atmosphere.atmosphericWaterVaporMassKilograms)
                                               : 0.0;
    const bool hasWarmStartArray =
        columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.size() == cellCount;
    double totalAreaSquareMeters = 0.0;
    double weightedWarmStartSum = 0.0;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        const double cellArea =
            (columnIndex < grid.cellAreasSquareMeters.size() &&
             std::isfinite(grid.cellAreasSquareMeters[columnIndex]) && grid.cellAreasSquareMeters[columnIndex] > 0.0)
                ? grid.cellAreasSquareMeters[columnIndex]
                : 0.0;
        totalAreaSquareMeters += cellArea;
        if (hasWarmStartArray) {
            const float warmStart = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[columnIndex];
            if (std::isfinite(warmStart) && warmStart > 0.0F) {
                weightedWarmStartSum += cellArea * static_cast<double>(warmStart);
            }
        }
    }

    if (totalAreaSquareMeters > 0.0 && weightedWarmStartSum > 0.0) {
        context.hasWarmStartPrecipitableWater = true;
        context.meanWarmStartPrecipitableWater = weightedWarmStartSum / totalAreaSquareMeters;
    }

    double globalVaporPartialPressurePascals = 0.0;
    if (waterVaporMassKilograms > 0.0) {
        if (std::isfinite(columns.atmosphere.waterVaporPartialPressurePascals) &&
            columns.atmosphere.waterVaporPartialPressurePascals > 0.0) {
            globalVaporPartialPressurePascals = columns.atmosphere.waterVaporPartialPressurePascals;
        } else if (totalAreaSquareMeters > 0.0 &&
                   std::isfinite(columns.parameters.surfaceGravityMetersPerSecondSquared) &&
                   columns.parameters.surfaceGravityMetersPerSecondSquared > 0.0) {
            globalVaporPartialPressurePascals =
                (waterVaporMassKilograms * columns.parameters.surfaceGravityMetersPerSecondSquared) /
                totalAreaSquareMeters;
        }
    }
    context.globalVaporSupply = waterVaporMassKilograms > 0.0
                                    ? simulation::math::evaluateSmoothStep(2.0, 80.0, globalVaporPartialPressurePascals)
                                    : 0.0;
    context.warmStartVaporScale =
        waterVaporMassKilograms > 0.0 ? context.globalVaporSupply : (anySurfaceWater ? 1.0 : 0.0);
    return context;
}

[[nodiscard]] inline double evaluateFastOrbitalLiveColumnSnowMoistureSupply(
    const simulation::planetColumns::PlanetColumns& columns, const FastOrbitalLiveSnowMoistureContext& context,
    std::uint32_t columnIndex) noexcept {
    if (!context.hasAtmosphere) {
        return 0.0;
    }
    if (context.hasWarmStartPrecipitableWater && context.meanWarmStartPrecipitableWater > 0.0) {
        const float rawWarmStart = columns.moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[columnIndex];
        const double relativeMoisture =
            (std::isfinite(rawWarmStart) && rawWarmStart > 0.0F)
                ? (static_cast<double>(rawWarmStart) / context.meanWarmStartPrecipitableWater)
                : 0.0;
        return std::clamp(
            simulation::math::evaluateSmoothStep(0.04, 0.45, relativeMoisture) * context.warmStartVaporScale, 0.0, 1.0);
    }
    const double glacialDepthMeters =
        std::max(0.0, readSafeColumnFieldValue(columns.glacialErosionDepthMeters, columnIndex));
    const double glacialSupply = simulation::math::evaluateSmoothStep(5.0, 80.0, glacialDepthMeters);
    return std::clamp(std::max(context.globalVaporSupply, glacialSupply), 0.0, 1.0);
}

} // namespace derivean::engine::surfaceExplorer::detail
