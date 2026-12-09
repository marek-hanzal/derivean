#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::render::world {

void selectVisibleSurfaceChunks(const engine::surfaceExplorer::SurfaceChunkStream& stream,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double planetRadiusMeters,
    double tangentOfHalfViewAngle, double aspectRatio, std::vector<glm::vec4>& visible) {
    visible.clear();
    const double tangentHorizontal = tangentOfHalfViewAngle * aspectRatio;
    const double horizontalMarginScale = std::hypot(1.0, tangentHorizontal);
    const double verticalMarginScale = std::hypot(1.0, tangentOfHalfViewAngle);
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::dvec3 planetOffset{0.0, planetRadiusMeters, 0.0};
    const glm::dvec3 observerFromCenter = view.eyeMeters + planetOffset;
    const double observerRadius = glm::length(observerFromCenter);
    const glm::dvec2 observerChart = planetRadiusMeters *
        glm::dvec2(observerFromCenter.x, observerFromCenter.z) / observerFromCenter.y;
    const double horizonAngle = std::acos(std::min(1.0, planetRadiusMeters / observerRadius));
    const double extentRatio = engine::surfaceExplorer::outerSurfaceChartExtentMeters / planetRadiusMeters;
    // In this chart, great-circle arcs are straight. The inverse projection can stretch an
    // arc by at most 1 + (chart distance / radius)^2 within the streamed square.
    const double horizonChartBound = planetRadiusMeters * horizonAngle * (1.0 + 2.0 * extentRatio * extentRatio);
    const double horizonChartBoundSquared = horizonChartBound * horizonChartBound;
    for (const auto& chunk : stream.chunks) {
        const double halfEdge = 0.5 * chunk.edgeMeters;
        const double west = chunk.westMeters;
        const double north = chunk.northMeters;
        const double eastDistance = std::max({west - observerChart.x, observerChart.x - west - chunk.edgeMeters, 0.0});
        const double southDistance = std::max({north - observerChart.y, observerChart.y - north - chunk.edgeMeters, 0.0});
        if (eastDistance * eastDistance + southDistance * southDistance > horizonChartBoundSquared) continue;
        const double boundingRadius = halfEdge * std::numbers::sqrt2;
        const auto center = engine::surfaceExplorer::projectSurfaceChart({west + halfEdge, north + halfEdge}, planetRadiusMeters);
        const auto relative = center - view.eyeMeters;
        const double depth = glm::dot(relative, view.look);
        if (depth < -boundingRadius ||
            std::abs(glm::dot(relative, view.right)) > depth * tangentHorizontal + boundingRadius * horizontalMarginScale ||
            std::abs(glm::dot(relative, viewUp)) > depth * tangentOfHalfViewAngle + boundingRadius * verticalMarginScale) {
            continue;
        }
        visible.emplace_back(chunk.westMeters, chunk.northMeters, chunk.edgeMeters, chunk.coarseEdges);
    }
}

} // namespace derivean::render::world
