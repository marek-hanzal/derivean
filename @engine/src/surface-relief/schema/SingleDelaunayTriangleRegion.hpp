#pragma once

#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Pre-gathered single spherical Delaunay triangle and Voronoi cell covering an entire geodesically convex
// chart rectangle, enabling exact O(1) barycentric interpolation with zero per-vertex Voronoi walks.
struct SingleDelaunayTriangleRegion {
    std::uint32_t triangleIndex = 0U;
    std::uint32_t nearestCellIndex = 0U;
    std::array<std::uint32_t, 3U> vertexCellIndices{};
    core::Vector3Double edgeNormalZero{};
    core::Vector3Double edgeNormalOne{};
    core::Vector3Double edgeNormalTwo{};
    std::array<double, 3U> vertexElevations{};
    std::array<double, 3U> vertexDamages{};
    std::array<double, 3U> vertexHorizons{};
    std::array<double, 3U> vertexSlopes{};
    std::array<CellStratigraphySummary, 3U> vertexStratigraphy{};
    std::array<double, 3U> vertexTemperaturesKelvin{};
    std::array<glm::vec3, 3U> vertexMatteAlbedoRgb{};
    std::array<SurfaceProcessPointSample, 3U> vertexProcessSamples{};
    bool hasTemperatures = false;
    bool hasMatteAlbedos = false;
    bool hasProcessSamples = false;
    bool valid = false;
};

} // namespace derivean::engine::surfaceExplorer
