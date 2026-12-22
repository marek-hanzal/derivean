#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

InitialMobileLayerSample evaluateInitialMobileLayerSample(const AuthoritativeFlowColumnData& interpolated) noexcept {
    const double cellTemperature = std::max(1.0, interpolated.temperatureKelvin);
    const double localLiquidFraction =
        interpolated.availableLiquidDepthMeters > 0.0
            ? simulation::surfaceFlow::evaluateCellLiquidFraction(
                  cellTemperature, interpolated.mixture.firstMeltSolidusTemperatureKelvin,
                  interpolated.mixture.liquidusTemperatureKelvin)
            : 0.0;
    const double percolationThreshold = std::clamp(interpolated.mixture.meltPercolationThreshold, 0.0, 0.999);
    const double mobileMeltFraction =
        localLiquidFraction > percolationThreshold
            ? std::clamp((localLiquidFraction - percolationThreshold) / (1.0 - percolationThreshold), 0.0, 1.0)
            : 0.0;
    double mobileDepth = 0.0;
    if (interpolated.hasAuthoritativePendingSurfaceFluid) {
        // Authoritative erupted/impact surface fluid preserves its true depth directly (bounded by free-surface cap)
        // whenever above percolation lockup, never clipped by the coarse mantle shell linear heuristic.
        mobileDepth =
            localLiquidFraction > percolationThreshold
                ? std::min(interpolated.availableLiquidDepthMeters, defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters)
                : 0.0;
    } else {
        const double activeLayerThickness =
            std::min(interpolated.shellThicknessMeters, defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters);
        mobileDepth = std::min(interpolated.availableLiquidDepthMeters, mobileMeltFraction * activeLayerThickness);
    }
    if (!(mobileDepth > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        mobileDepth = 0.0;
    }
    return InitialMobileLayerSample{
        .temperatureKelvin = cellTemperature,
        .liquidMassFraction = localLiquidFraction,
        .mobileDepthMeters = mobileDepth,
    };
}

void applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation, glm::dvec3 unitDirection,
    std::uint32_t& authoritativeElevationHintInOut, AuthoritativeFlowColumnData& interpolatedInOut,
    const planetRun::Snapshot* /*planetSnapshot*/) noexcept {
    double authoritativeSkinKelvin = 0.0;
    glm::vec3 authoritativeAlbedoRgb = interpolatedInOut.matteAlbedoRgb;
    if (authoritativeElevation.active) {
        interpolatedInOut.elevationMeters = authoritativeElevation.sampleElevationMeters(
            unitDirection, authoritativeElevationHintInOut, &authoritativeSkinKelvin, &authoritativeAlbedoRgb);
        if (std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin > 0.0) {
            interpolatedInOut.surfaceSkinTemperatureKelvin = authoritativeSkinKelvin;
        }
        interpolatedInOut.matteAlbedoRgb = authoritativeAlbedoRgb;
    }
}

simulation::surfaceFlow::SurfaceFlowCellState buildInitialSurfaceFlowCellState(
    const AuthoritativeFlowColumnData& interpolated, double bedElevationMeters, double mobileDepthMeters,
    double cellTemperatureKelvin, double localLiquidFraction, double boundaryRelaxationPerSecond) noexcept {
    const auto& mixture = interpolated.mixture;
    return simulation::surfaceFlow::SurfaceFlowCellState{
        .bedElevationMeters = bedElevationMeters,
        .mobileDepthMeters = mobileDepthMeters,
        .accretedBedThicknessMeters = 0.0,
        .temperatureKelvin = cellTemperatureKelvin,
        .densityKilogramsPerCubicMeter = mixture.densityKilogramsPerCubicMeter,
        .liquidMassFraction = localLiquidFraction,
        .specificHeatCapacityJoulesPerKilogramKelvin = mixture.specificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatOfFusionJoulesPerKilogram = mixture.latentHeatOfFusionJoulesPerKilogram,
        .solidusTemperatureKelvin = mixture.firstMeltSolidusTemperatureKelvin,
        .liquidusTemperatureKelvin = mixture.liquidusTemperatureKelvin,
        .liquidViscosityPascalSeconds = mixture.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = mixture.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = mixture.meltPercolationThreshold,
        .thermalConductivityWattsPerMeterKelvin = mixture.thermalConductivityWattsPerMeterKelvin,
        .surfaceEmissivity = mixture.surfaceEmissivity,
        .surfaceAlbedo = mixture.surfaceAlbedo,
        .gravityMetersPerSecondSquared = interpolated.gravityMetersPerSecondSquared,
        .substrateTemperatureKelvin = interpolated.substrateTemperatureKelvin,
        .substrateConductanceWattsPerSquareMeterKelvin = interpolated.substrateConductanceWattsPerSquareMeterKelvin,
        .boundaryPrescribedHeadMeters = interpolated.elevationMeters,
        .boundaryRelaxationRatePerSecond = boundaryRelaxationPerSecond,
        .boundaryTemperatureKelvin = cellTemperatureKelvin,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
