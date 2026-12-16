#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <map>

namespace derivean::engine::surfaceFlowPatch {

struct InitialMobileLayerSample {
    double temperatureKelvin = 1.0;
    double liquidMassFraction = 0.0;
    double mobileDepthMeters = 0.0;
};

// Barycentrically interpolates authoritative Voronoi column properties across a dual Delaunay triangle
// (linearly for thermodynamic/geometric quantities, logarithmically for viscosities).
[[nodiscard]] AuthoritativeFlowColumnData interpolateAuthoritativeFlowColumnData(
    const std::array<const AuthoritativeFlowColumnData*, 3>& vertices,
    const std::array<double, 3>& barycentricWeights) noexcept;

// Resolves and barycentrically interpolates the authoritative Voronoi columns enclosing unitDirection.
[[nodiscard]] AuthoritativeFlowColumnData sampleAuthoritativeFlowColumnAtDirection(
    const planetRun::Snapshot& planetSnapshot, glm::dvec3 unitDirection, std::uint32_t& triangleHintInOut,
    std::map<std::uint32_t, AuthoritativeFlowColumnData>& columnCache);

// Evaluates initial temperature, liquid mass fraction, and hydrostatic mobile layer depth from column data.
[[nodiscard]] InitialMobileLayerSample evaluateInitialMobileLayerSample(
    const AuthoritativeFlowColumnData& interpolated) noexcept;

// Applies unified authoritative elevation, skin temperature, EOS albedo, and genuine molten Stage C/B cascade melt
// channels (T_skin >= surface-cap solidus with mobile fluid depth) into an interpolated flow column. Strictly a no-op
// for melt depth & temperature on cold rock (T_skin < solidus) and preserves global magma-ocean columns untouched.
inline void applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation, glm::dvec3 unitDirection,
    std::uint32_t& authoritativeElevationHintInOut, AuthoritativeFlowColumnData& interpolatedInOut) noexcept {
    if (!authoritativeElevation.active) {
        return;
    }
    double authoritativeSkinKelvin = 0.0;
    glm::vec3 authoritativeAlbedoRgb{};
    surfaceExplorer::UnifiedAuthoritativeElevationSampler::CascadeMoltenFluidSample cascadeMelt{};
    interpolatedInOut.elevationMeters =
        authoritativeElevation.sampleElevationMeters(unitDirection, authoritativeElevationHintInOut,
                                                     &authoritativeSkinKelvin, &authoritativeAlbedoRgb, &cascadeMelt);
    if (std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin > 0.0) {
        interpolatedInOut.surfaceSkinTemperatureKelvin = authoritativeSkinKelvin;
    }
    interpolatedInOut.matteAlbedoRgb = authoritativeAlbedoRgb;
    if (interpolatedInOut.availableLiquidDepthMeters <= simulation::surfaceFlow::defaultWettingThresholdMeters &&
        std::isfinite(cascadeMelt.mobileDepthMeters) &&
        cascadeMelt.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
        std::isfinite(authoritativeSkinKelvin) && authoritativeSkinKelvin >= cascadeMelt.solidusTemperatureKelvin &&
        cascadeMelt.liquidusTemperatureKelvin > cascadeMelt.solidusTemperatureKelvin) {
        interpolatedInOut.availableLiquidDepthMeters = cascadeMelt.mobileDepthMeters;
        interpolatedInOut.temperatureKelvin = std::max(interpolatedInOut.temperatureKelvin, authoritativeSkinKelvin);
        interpolatedInOut.mixture.firstMeltSolidusTemperatureKelvin = cascadeMelt.solidusTemperatureKelvin;
        interpolatedInOut.mixture.massWeightedSolidusTemperatureKelvin = cascadeMelt.solidusTemperatureKelvin;
        interpolatedInOut.mixture.liquidusTemperatureKelvin = cascadeMelt.liquidusTemperatureKelvin;
    }
}

// Builds a data-driven SurfaceFlowCellState directly from interpolated authoritative column properties.
[[nodiscard]] simulation::surfaceFlow::SurfaceFlowCellState buildInitialSurfaceFlowCellState(
    const AuthoritativeFlowColumnData& interpolated, double bedElevationMeters, double mobileDepthMeters,
    double cellTemperatureKelvin, double localLiquidFraction, double boundaryRelaxationPerSecond) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
