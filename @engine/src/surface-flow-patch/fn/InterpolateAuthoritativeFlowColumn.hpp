#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <array>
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

// Builds a data-driven SurfaceFlowCellState directly from interpolated authoritative column properties.
[[nodiscard]] simulation::surfaceFlow::SurfaceFlowCellState buildInitialSurfaceFlowCellState(
    const AuthoritativeFlowColumnData& interpolated, double bedElevationMeters, double mobileDepthMeters,
    double cellTemperatureKelvin, double localLiquidFraction, double boundaryRelaxationPerSecond) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
