#pragma once

#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct LocatedPlanetaryDelaunayTriangle {
    core::Vector3Double direction{};
    std::uint32_t nearestCellIndex = 0U;
    std::uint32_t triangleIndex = 0U;
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    std::array<double, 3U> barycentricWeights{};
    std::array<double, 3U> vertexElevations{};
    std::array<double, 3U> vertexDamages{};
    std::array<double, 3U> vertexHorizons{};
    std::array<double, 3U> vertexSlopes{};
    std::array<CellStratigraphySummary, 3U> vertexStratigraphy{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 fallbackAlbedo{0.14f, 0.125f, 0.105f};
    float mobileFluidDepthMeters = 0.0f;
    float liquidMassFraction = 0.0f;
    float solidusTemperatureKelvin = 0.0f;
    float liquidusTemperatureKelvin = 0.0f;
    float meltPercolationThreshold = 0.40f;
    bool hasNearbyMoltenFluid = false;
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr;
};

} // namespace derivean::engine::surfaceExplorer
