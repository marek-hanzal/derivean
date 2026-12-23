#pragma once

#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

struct WaterCellSurfaceOverlay {
    double surfaceElevationMeters = 0.0;
    double skinTemperatureKelvin = 0.0;
    glm::vec3 matteAlbedoRgb{0.0f};
};

// Single-owner Water cell skin-temperature reconstruction shared across snapshot overlays, single-tile steps, coupled
// multi-tile steps, and bolide thermal injection. Dry cells keep dry rock skin temperature; initially wet cells keep
// exact static skin temperature at rest (including cold polar columns under sea ice) plus positive/negative bulk water
// temperature excursions; newly flooded dry beaches take the incoming liquid water temperature.
[[nodiscard]] inline double evaluateWaterFlowCellSkinTemperatureKelvin(double mobileDepthMeters,
                                                                       double initialSkinTemperatureKelvin,
                                                                       double initialBulkTemperatureKelvin,
                                                                       double currentBulkTemperatureKelvin) noexcept {
    if (!(mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return initialSkinTemperatureKelvin;
    }
    return (initialBulkTemperatureKelvin > 0.0)
               ? std::max(1.0,
                          initialSkinTemperatureKelvin + (currentBulkTemperatureKelvin - initialBulkTemperatureKelvin))
               : currentBulkTemperatureKelvin;
}

// Evaluates physical Pope & Fry (1997) ocean water depth optics for a single liquid-water flow cell. Dry cells
// (mobileDepthMeters <= wetting threshold) return dry seabed elevation, dry rock albedo, and dry skin temperature
// verbatim so tsunami run-up and drawdown transition smoothly across dry beaches. Crisp sub-meter polygonal sea-ice
// floes are composited on top at 0.25 m resolution by compositeSurfaceReliefOverlays without 2 m grid blurring.
[[nodiscard]] inline WaterCellSurfaceOverlay evaluateWaterFlowCellSurfaceOverlay(
    double bedElevationMeters, double mobileDepthMeters, double submergedAbyssalDepthMeters,
    double initialSkinTemperatureKelvin, double initialBulkTemperatureKelvin, double currentBulkTemperatureKelvin,
    glm::vec3 dryBedAlbedoRgb) noexcept {
    const double skinTemperatureKelvin = evaluateWaterFlowCellSkinTemperatureKelvin(
        mobileDepthMeters, initialSkinTemperatureKelvin, initialBulkTemperatureKelvin, currentBulkTemperatureKelvin);
    if (!(mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return WaterCellSurfaceOverlay{
            .surfaceElevationMeters = bedElevationMeters,
            .skinTemperatureKelvin = skinTemperatureKelvin,
            .matteAlbedoRgb = dryBedAlbedoRgb,
        };
    }
    const double opticalWaterDepthMeters = std::max(0.0, submergedAbyssalDepthMeters) + mobileDepthMeters;
    const glm::vec3 waterAlbedoRgb =
        surfaceExplorer::evaluatePopeFryWaterAlbedoRgb(dryBedAlbedoRgb, opticalWaterDepthMeters);
    return WaterCellSurfaceOverlay{
        .surfaceElevationMeters = bedElevationMeters + mobileDepthMeters,
        .skinTemperatureKelvin = skinTemperatureKelvin,
        .matteAlbedoRgb = waterAlbedoRgb,
    };
}

// Modulates a cell's authoritative planetary equation-of-state matte diffuse albedo for active local fluid/crust
// evolution. Guarantees:
// 1. Exact 0.0000 delta (returns baseMatteAlbedoRgb verbatim) whenever mobileDepthMeters <= 0 and
//    accretedBedThicknessMeters <= 0 (all cold, dry, or immobile rock across all six equation-of-state species).
// 2. Exact 0.0000 delta at undisturbed initial state (currentSkinTemperatureKelvin <= initialSkinTemperatureKelvin).
// 3. Smoothly matches surfaceExplorer::modulateStratumMatteAlbedoRgb high-temperature molten scoria darkening
//    (> 900 K) whenever hotter active fluid or fresh crust advances over cooler base rock.
[[nodiscard]] inline glm::vec3 evaluateLocalFlowCellMatteAlbedoRgb(glm::vec3 baseMatteAlbedoRgb,
                                                                   double initialSkinTemperatureKelvin,
                                                                   double currentSkinTemperatureKelvin,
                                                                   double mobileDepthMeters,
                                                                   double accretedBedThicknessMeters) noexcept {
    const double totalFluidLayerMeters = std::max(0.0, mobileDepthMeters) + std::max(0.0, accretedBedThicknessMeters);
    if (!(totalFluidLayerMeters > 0.0) || !std::isfinite(currentSkinTemperatureKelvin)) {
        return baseMatteAlbedoRgb;
    }

    constexpr double moltenDarkeningStartKelvin = 900.0;
    constexpr double moltenDarkeningSpanKelvin = 600.0;
    constexpr double fullOpticalLayerThicknessMeters = 0.05;
    constexpr glm::vec3 moltenScoriaAlbedoRgb{0.052f, 0.042f, 0.038f};

    const double safeInitialKelvin = (std::isfinite(initialSkinTemperatureKelvin) && initialSkinTemperatureKelvin > 0.0)
                                         ? initialSkinTemperatureKelvin
                                         : currentSkinTemperatureKelvin;
    const double initialDarkening =
        std::clamp((safeInitialKelvin - moltenDarkeningStartKelvin) / moltenDarkeningSpanKelvin, 0.0, 1.0);
    const double currentDarkening =
        std::clamp((currentSkinTemperatureKelvin - moltenDarkeningStartKelvin) / moltenDarkeningSpanKelvin, 0.0, 1.0);
    if (!(currentDarkening > initialDarkening) || !(initialDarkening < 1.0)) {
        return baseMatteAlbedoRgb;
    }

    const double layerCoverage = std::clamp(totalFluidLayerMeters / fullOpticalLayerThicknessMeters, 0.0, 1.0);
    const double incrementalDarkening =
        layerCoverage * std::clamp((currentDarkening - initialDarkening) / (1.0 - initialDarkening), 0.0, 1.0);
    return glm::clamp(glm::mix(baseMatteAlbedoRgb, moltenScoriaAlbedoRgb, static_cast<float>(incrementalDarkening)),
                      glm::vec3{0.01f}, glm::vec3{0.95f});
}

} // namespace derivean::engine::surfaceFlowPatch
