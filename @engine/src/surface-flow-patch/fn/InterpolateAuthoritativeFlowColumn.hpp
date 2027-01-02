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
#include <flat_map>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

using AuthoritativeFlowColumnCache = std::flat_map<std::uint32_t, AuthoritativeFlowColumnData>;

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
    AuthoritativeFlowColumnCache& columnCache);

// Evaluates initial temperature, liquid mass fraction, and hydrostatic mobile layer depth from column data.
[[nodiscard]] InitialMobileLayerSample evaluateInitialMobileLayerSample(
    const AuthoritativeFlowColumnData& interpolated) noexcept;

// Applies unified authoritative elevation, skin temperature, EOS albedo, authoritative CrustalSurfaceState
// pendingMobileSurfaceFluid (real basalt/species depth, temperature, and EOS), and genuine molten Stage C/B cascade
// melt channels into an interpolated flow column. Uses real surface fluid temperature (never max(T_mantle, T_skin)).
void applyAuthoritativeElevationAndCascadeMeltToFlowColumn(
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation, glm::dvec3 unitDirection,
    std::uint32_t& authoritativeElevationHintInOut, AuthoritativeFlowColumnData& interpolatedInOut,
    const planetRun::Snapshot* planetSnapshot = nullptr,
    surfaceExplorer::OceanAndSeaIceSurfaceDecomposition* oceanDecompositionOut = nullptr) noexcept;

// Builds a data-driven SurfaceFlowCellState directly from interpolated authoritative column properties.
[[nodiscard]] simulation::surfaceFlow::SurfaceFlowCellState buildInitialSurfaceFlowCellState(
    const AuthoritativeFlowColumnData& interpolated, double bedElevationMeters, double mobileDepthMeters,
    double cellTemperatureKelvin, double localLiquidFraction, double boundaryRelaxationPerSecond) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
