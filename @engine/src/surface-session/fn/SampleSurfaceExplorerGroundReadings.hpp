#pragma once

#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SmoothSurfaceRamp.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-session/schema/SurfaceExplorerGroundReadings.hpp"
#include "surface-thermal-cycle/fn/EvaluateSurfaceThermalCycleFromRelief.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceSession {

// Samples the authoritative ground elevation, outer radiating skin temperature (including Day-Time seasonal and
// diurnal temperature cycle when thermalCycleContext is supplied), local interpolated water depth, and sea-ice cover
// directly beneath the 3D surface explorer.
[[nodiscard]] inline SurfaceExplorerGroundReadings sampleSurfaceExplorerGroundReadings(
    const surfaceExplorer::SurfaceRelief* relief, const surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, const planetRun::Snapshot* snapshot = nullptr,
    const surfaceThermalCycle::SurfaceThermalCycleContext* thermalCycleContext = nullptr) noexcept {
    SurfaceExplorerGroundReadings readings{};
    if (relief == nullptr) {
        return readings;
    }
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    double continuousElevationMeters = 0.0;
    const glm::dvec3 groundDirection = surfaceExplorer::surfaceGroundDirection(explorer, planetRadiusMeters);
    const auto surfaceSample = surfaceExplorer::sampleSurfaceReliefWithHint(*relief, groundDirection, triangleHint,
                                                                            &continuousElevationMeters);
    readings.groundElevationMeters = (explorer.insideSurfaceGap && surfaceExplorer::hasSurfaceGap(surfaceSample.column))
                                         ? (surfaceSample.column.floorLayer * surfaceExplorer::surfaceVoxelHeightMeters)
                                         : continuousElevationMeters;
    const double annualMeanSkinTemperatureKelvin =
        (std::isfinite(surfaceSample.surfaceTemperatureKelvin) && surfaceSample.surfaceTemperatureKelvin > 0.0f)
            ? static_cast<double>(surfaceSample.surfaceTemperatureKelvin)
            : 0.0;
    readings.surfaceSkinTemperatureKelvin = annualMeanSkinTemperatureKelvin;
    if (snapshot != nullptr) {
        if (const auto* columns = snapshot->columns();
            columns != nullptr && surfaceSample.nearestColumnIndex < columns->columnCount()) {
            const auto bulkCrust =
                simulation::planetColumns::computeColumnCrustBulkProperties(*columns, surfaceSample.nearestColumnIndex);
            if (std::isfinite(bulkCrust.ironMassFraction)) {
                readings.surfaceIronMassFraction = std::clamp(bulkCrust.ironMassFraction, 0.0, 1.0);
                readings.hasSurfaceIronMassFraction = true;
            }
        }
    }
    readings.surfaceLiquidMassFraction =
        std::isfinite(surfaceSample.liquidMassFraction)
            ? std::clamp(static_cast<double>(surfaceSample.liquidMassFraction), 0.0, 1.0)
            : 0.0;
    const auto& ocean = surfaceSample.oceanSurfaceDecomposition;
    const bool hasLocalWater =
        ocean.hasWater && std::isfinite(ocean.effectiveWaterDepthMeters) && ocean.effectiveWaterDepthMeters > 0.0;
    // Preserve full multi-kilometer planetary ocean depth when the local 128x128 SWE patch caps its active mobile
    // layer at defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters (16 m), while keeping exact dynamic shallow depths.
    const double reportedWaterDepthMeters =
        hasLocalWater
            ? ((std::isfinite(ocean.planetaryWaterDepthMeters) &&
                ocean.planetaryWaterDepthMeters > surfaceFlowPatch::defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters)
                   ? ocean.planetaryWaterDepthMeters
                   : ocean.effectiveWaterDepthMeters)
            : 0.0;
    readings.surfaceWaterDepthMeters = reportedWaterDepthMeters;
    if (hasLocalWater) {
        const double concentration = std::isfinite(ocean.seaIceConcentrationFraction)
                                         ? std::clamp(static_cast<double>(ocean.seaIceConcentrationFraction), 0.0, 1.0)
                                         : 0.0;
        const double blend = std::isfinite(ocean.seaIceBlendWeight)
                                 ? std::clamp(static_cast<double>(ocean.seaIceBlendWeight), 0.0, 1.0)
                                 : 0.0;
        const double shorelineIceTaper = surfaceExplorer::smoothSurfaceRamp(reportedWaterDepthMeters, 0.05, 0.60);
        readings.surfaceSeaIceFraction = concentration > 0.0 ? (concentration * shorelineIceTaper) : blend;
    }
    if (thermalCycleContext != nullptr && annualMeanSkinTemperatureKelvin > 0.0) {
        const core::Vector3Double groundDirectionCore{groundDirection.x, groundDirection.y, groundDirection.z};
        readings.thermalCycle = surfaceThermalCycle::evaluateSurfaceThermalCycleFromRelief(
            *relief, groundDirectionCore, *thermalCycleContext, annualMeanSkinTemperatureKelvin,
            reportedWaterDepthMeters, readings.surfaceSeaIceFraction, readings.surfaceLiquidMassFraction);
        readings.thermalCycleActive = true;
        readings.surfaceSkinTemperatureKelvin = readings.thermalCycle.instantaneousSurfaceTemperatureKelvin;
        if (hasLocalWater && readings.surfaceLiquidMassFraction < 0.05) {
            const double shorelineIceTaper = surfaceExplorer::smoothSurfaceRamp(reportedWaterDepthMeters, 0.05, 0.60);
            const double seasonalFreezeFraction =
                readings.thermalCycle.seasonalSurfaceFluidFreezeFraction * shorelineIceTaper;
            if (readings.thermalCycle.seasonalTemperatureOffsetKelvin < -0.5) {
                readings.surfaceSeaIceFraction = std::max(readings.surfaceSeaIceFraction, seasonalFreezeFraction);
            } else if (readings.thermalCycle.seasonalTemperatureOffsetKelvin > 0.5 &&
                       readings.surfaceSeaIceFraction < 0.99) {
                readings.surfaceSeaIceFraction = std::min(readings.surfaceSeaIceFraction, seasonalFreezeFraction);
            }
        }
    }
    return readings;
}

} // namespace derivean::engine::surfaceSession
