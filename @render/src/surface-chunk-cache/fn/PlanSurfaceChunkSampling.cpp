#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

glm::dvec3 computeSurfaceChartDirection(const SurfaceExplorer& explorer, glm::dvec2 positionMeters,
                                        double radiusMeters) noexcept {
    const glm::dvec2 slope = positionMeters / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

SurfaceChunkSampling planSurfaceChunkSampling(glm::vec4 chunk, const SurfaceRelief& /*relief*/,
                                              const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer,
                                              double radiusMeters, bool /*ignoreLocalFlow*/) noexcept {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const glm::dvec2 firstCornerChart{static_cast<double>(chunk.x) - borderPaddingMeters,
                                      static_cast<double>(chunk.y) - borderPaddingMeters};
    std::uint32_t hintTriangleIndex = invalidDelaunayTriangleHint;
    if (planetary.grid != nullptr && planetary.interpolateDelaunay) {
        const glm::dvec3 unit = computeSurfaceChartDirection(explorer, firstCornerChart, radiusMeters);
        const auto location = ::derivean::world::voronoiSphere::locateDelaunayBarycentricWithHint(
            *planetary.grid, {unit.x, unit.y, unit.z}, hintTriangleIndex);
        hintTriangleIndex = location.triangleIndex;
    }
    return {chunk, hintTriangleIndex, std::nullopt};
}

} // namespace derivean::render::world
