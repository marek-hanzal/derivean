#pragma once

#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <array>

namespace derivean::engine::surfaceFlowPatch {

// Barycentrically interpolates authoritative Voronoi column properties across a dual Delaunay triangle
// (linearly for thermodynamic/geometric quantities, logarithmically for viscosities).
[[nodiscard]] AuthoritativeFlowColumnData interpolateAuthoritativeFlowColumnData(
    const std::array<const AuthoritativeFlowColumnData*, 3>& vertices,
    const std::array<double, 3>& barycentricWeights) noexcept;

// Builds a data-driven SurfaceFlowCellState directly from interpolated authoritative column properties.
[[nodiscard]] simulation::surfaceFlow::SurfaceFlowCellState buildInitialSurfaceFlowCellState(
    const AuthoritativeFlowColumnData& interpolated, double bedElevationMeters, double mobileDepthMeters,
    double cellTemperatureKelvin, double localLiquidFraction, double boundaryRelaxationPerSecond) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
