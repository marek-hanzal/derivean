#pragma once

#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double dayTimeElevationChangeToleranceMeters = 1.0e-3;
inline constexpr double dayTimeWaterDepthChangeToleranceMeters = 1.0e-3;
inline constexpr double dayTimeSeaIceFractionChangeTolerance = 1.0e-2;
inline constexpr double dayTimeLiquidFractionChangeTolerance = 1.0e-3;
inline constexpr double dayTimeBrittleDamageChangeTolerance = 1.0e-2;
inline constexpr double dayTimeIncandescentTemperatureThresholdKelvin = 600.0;
inline constexpr double dayTimeIncandescentTemperatureDeltaKelvin = 25.0;
inline constexpr double dayTimeImpactFluenceChangeTolerance = 1.0e-6;

// Detects whether a continuous DayTime planetary column commit altered macroscopic relief, surface water/ice,
// incandescent melt, brittle damage, or crater catalog state relative to the resident PlanetarySurfaceRelief.
// Ambient diurnal skin-temperature drift below incandescence returns false so static/volumetric terrain caches stay
// resident without full-scene wave-rebuilds on every DayTime tick.
[[nodiscard]] inline bool hasPlanetaryDayTimeCrustalGeometryChanged(
    const PlanetarySurfaceRelief& previousRelief, const simulation::planetColumns::PlanetColumns& columns) noexcept {
    if (!previousRelief.grid || !columns.grid || previousRelief.grid != columns.grid) {
        return true;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || previousRelief.cellElevationsMeters.size() != cellCount ||
        previousRelief.cellSurfaceTemperaturesKelvin.size() != cellCount ||
        previousRelief.cellPlasticDamages.size() != cellCount) {
        return true;
    }
    const auto* previousCatalog = previousRelief.impactCatalog.get();
    if (previousCatalog != nullptr) {
        if (previousCatalog->macroCraters.size() != columns.impactCraters.macroCraters.size()) {
            return true;
        }
    } else if (!columns.impactCraters.macroCraters.empty()) {
        return true;
    }

    const auto& grid = *columns.grid;
    const bool hasPreviousWater = previousRelief.hydrosphere.cellWaterDepthMeters.size() == cellCount;
    const bool hasPreviousIce = previousRelief.hydrosphere.cellSurfaceIceFraction.size() == cellCount;
    const bool hasPreviousLiquid = previousRelief.cellLiquidMassFractions.size() == cellCount;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double rawElevation = columns.elevationMeters[cellIndex];
        const double nextElevationMeters = std::isfinite(rawElevation) ? rawElevation : 0.0;
        if (std::abs(nextElevationMeters - previousRelief.cellElevationsMeters[cellIndex]) >
            dayTimeElevationChangeToleranceMeters) {
            return true;
        }

        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double nextWaterDepthMeters =
            (cellArea > 0.0 && columns.waterMassKilograms[cellIndex] > 0.0)
                ? (columns.waterMassKilograms[cellIndex] /
                   (cellArea * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                : 0.0;
        const double previousWaterDepthMeters =
            hasPreviousWater ? static_cast<double>(previousRelief.hydrosphere.cellWaterDepthMeters[cellIndex]) : 0.0;
        if (std::abs(nextWaterDepthMeters - previousWaterDepthMeters) > dayTimeWaterDepthChangeToleranceMeters) {
            return true;
        }

        const double nextIceFraction = (nextWaterDepthMeters > 0.0 && columns.surfaceIceMassKilograms[cellIndex] > 0.0)
                                           ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                           : 0.0;
        const double previousIceFraction =
            hasPreviousIce ? static_cast<double>(previousRelief.hydrosphere.cellSurfaceIceFraction[cellIndex]) : 0.0;
        if (std::abs(nextIceFraction - previousIceFraction) > dayTimeSeaIceFractionChangeTolerance) {
            return true;
        }

        const double nextLiquidFraction = readColumnEffectiveSurfaceLiquidFraction(columns, cellIndex);
        const double previousLiquidFraction =
            hasPreviousLiquid ? static_cast<double>(previousRelief.cellLiquidMassFractions[cellIndex]) : 0.0;
        if (std::abs(nextLiquidFraction - previousLiquidFraction) > dayTimeLiquidFractionChangeTolerance) {
            return true;
        }

        const double rawTemperature = columns.surfaceTemperatureKelvin[cellIndex];
        const double nextTemperatureKelvin =
            (std::isfinite(rawTemperature) && rawTemperature > 0.0) ? rawTemperature : 0.0;
        const double previousTemperatureKelvin =
            static_cast<double>(previousRelief.cellSurfaceTemperaturesKelvin[cellIndex]);
        if ((nextTemperatureKelvin >= dayTimeIncandescentTemperatureThresholdKelvin ||
             previousTemperatureKelvin >= dayTimeIncandescentTemperatureThresholdKelvin) &&
            std::abs(nextTemperatureKelvin - previousTemperatureKelvin) > dayTimeIncandescentTemperatureDeltaKelvin) {
            return true;
        }

        const double nextBrittleDamage = std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0);
        if (std::abs(nextBrittleDamage - static_cast<double>(previousRelief.cellPlasticDamages[cellIndex])) >
            dayTimeBrittleDamageChangeTolerance) {
            return true;
        }

        const double nextFluence =
            simulation::crustalImpacts::readCellMaximumActiveFluence(columns.impactCraters, cellIndex);
        const double previousFluence =
            previousCatalog != nullptr
                ? simulation::crustalImpacts::readCellMaximumActiveFluence(*previousCatalog, cellIndex)
                : 0.0;
        if (std::abs(nextFluence - previousFluence) > dayTimeImpactFluenceChangeTolerance) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceExplorer::detail
