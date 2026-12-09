#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "post-impact-lid-deformation/constant/PostImpactLidDeformationGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>

#include <array>
#include <limits>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

namespace {

[[nodiscard]] bool mayOverlapProjectedArea(const std::array<glm::dvec3, 4>& corners,
    glm::dvec3 up, glm::dvec3 east, glm::dvec3 south, glm::dvec2 halfExtentMeters, double radiusMeters) {
    glm::dvec2 minimum{std::numeric_limits<double>::infinity()};
    glm::dvec2 maximum = -minimum;
    int front = 0;
    for (const auto& direction : corners) {
        const double depth = glm::dot(direction, up);
        if (depth <= 0.0) continue;
        ++front;
        const auto footprint = (radiusMeters / depth) * glm::dvec2{glm::dot(direction, east), glm::dot(direction, south)};
        minimum = glm::min(minimum, footprint);
        maximum = glm::max(maximum, footprint);
    }
    if (front == 0) return false;
    // Inside one tangent hemisphere the projected extrema lie at the corners.
    return front != static_cast<int>(corners.size()) ||
        (minimum.x <= halfExtentMeters.x && maximum.x >= -halfExtentMeters.x &&
            minimum.y <= halfExtentMeters.y && maximum.y >= -halfExtentMeters.y);
}

[[nodiscard]] std::optional<float> findUniformElevation(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
    double radiusMeters, glm::ivec2 minimumCell) {
    if (!relief) return 0.0f;
    constexpr int width = static_cast<int>(cellsPerSurfaceChunkSide);
    const auto worldCorner = [&](int east, int south) {
        const auto chart = glm::dvec2(minimumCell + glm::ivec2{east, south}) / (radiusMeters * surfaceCellsPerMeter);
        return surfaceDirectionToWorld(explorer, {chart.x, 1.0, chart.y});
    };
    const std::array corners{worldCorner(-1, -1), worldCorner(width + 1, -1),
        worldCorner(-1, width + 1), worldCorner(width + 1, width + 1)};
    if (relief->columnWidthCells > 0) {
        constexpr int columns = ::derivean::simulation::postImpact::postImpactPatchColumnsPerSide;
        const double halfPatch = static_cast<double>(columns * relief->columnWidthCells / 2) / surfaceCellsPerMeter;
        if (mayOverlapProjectedArea(corners, relief->up, relief->east, relief->south, glm::dvec2{halfPatch}, radiusMeters)) {
            return std::nullopt;
        }
    }
    if (!relief->regions) return static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference));
    const auto regionAt = [](glm::dvec3 direction) {
        return ::derivean::simulation::postImpact::locatePostImpactPlanetRegion({direction.x, direction.y, direction.z});
    };
    const std::size_t region = regionAt(corners.front());
    // A spherical Voronoi cell is an intersection of half spaces through the sphere centre.
    for (std::size_t corner = 1; corner < corners.size(); ++corner) {
        if (regionAt(corners[corner]) != region) return std::nullopt;
    }
    if (relief->regions->lidDeformations) {
        const double bankWidth = ::derivean::simulation::postImpact::lidDeformationBankWidthMeters;
        for (const auto& deformation : *relief->regions->lidDeformations) {
            if (deformation.firstVolumeCorrectionCubicMetersPerSquareMeter == 0.0 ||
                (region != deformation.firstRegion && region != deformation.secondRegion)) continue;
            if (mayOverlapProjectedArea(corners, deformation.up, deformation.east, deformation.south,
                {bankWidth, 0.5 * bankWidth}, radiusMeters)) return std::nullopt;
        }
    }
    return static_cast<float>(surfaceVoxelColumnElevationMeters(relief->regions->columns[region]));
}

} // namespace

JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
    double radiusMeters, glm::ivec2 minimumCell) {
    constexpr int width = static_cast<int>(cellsPerSurfaceChunkSide);
    constexpr float cellMeters = 1.0f / static_cast<float>(surfaceCellsPerMeter);
    JPH::TriangleList triangles;
    const auto appendQuad = [&](JPH::Float3 first, JPH::Float3 second, JPH::Float3 third, JPH::Float3 fourth) {
        triangles.emplace_back(first, second, third);
        triangles.emplace_back(first, third, fourth);
    };
    const auto appendRoof = [&](float west, float north, float east, float south, float height) {
        appendQuad({west, height, north}, {west, height, south}, {east, height, south}, {east, height, north});
    };
    // Sample one extra cell on each side so we emit only exposed faces, including across tile joins.
    std::array<std::array<float, width + 2>, width + 2> elevations{};
    const auto sampleElevation = [&](int east, int south) {
        if (!relief) return 0.0f;
        const auto center = readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{east, south}) / radiusMeters;
        const auto direction = surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y});
        return static_cast<float>(sampleBaseSurfaceReliefElevationMeters(*relief, direction, radiusMeters));
    };
    auto uniformElevation = findUniformElevation(explorer, relief, radiusMeters, minimumCell);
    if (!uniformElevation) {
        const float reference = sampleElevation(0, 0);
        bool uniform = true;
        for (int south = -1; south <= width; ++south) {
            for (int east = -1; east <= width; ++east) {
                const float top = sampleElevation(east, south);
                elevations[south + 1][east + 1] = top;
                uniform = uniform && top == reference;
            }
        }
        if (uniform) uniformElevation = reference;
    }

    if (uniformElevation) {
        // The extra ring is known to be at the same height. Extend over it so a query crossing
        // two coplanar tiles has continuous support and no exposed triangle edge at the join.
        appendRoof(-cellMeters, -cellMeters, (width + 1) * cellMeters, (width + 1) * cellMeters, *uniformElevation);
    } else {
        for (int south = 0; south < width; ++south) {
            for (int east = 0; east < width; ++east) {
                const float westEdge = static_cast<float>(east) * cellMeters;
                const float northEdge = static_cast<float>(south) * cellMeters;
                const float eastEdge = westEdge + cellMeters;
                const float southEdge = northEdge + cellMeters;
                const float height = elevations[south + 1][east + 1];
                appendRoof(westEdge, northEdge, eastEdge, southEdge, height);
                const float westHeight = elevations[south + 1][east];
                if (westHeight < height) {
                    appendQuad({westEdge, westHeight, northEdge}, {westEdge, westHeight, southEdge},
                        {westEdge, height, southEdge}, {westEdge, height, northEdge});
                }
                const float eastHeight = elevations[south + 1][east + 2];
                if (eastHeight < height) {
                    appendQuad({eastEdge, eastHeight, southEdge}, {eastEdge, eastHeight, northEdge},
                        {eastEdge, height, northEdge}, {eastEdge, height, southEdge});
                }
                const float northHeight = elevations[south][east + 1];
                if (northHeight < height) {
                    appendQuad({eastEdge, northHeight, northEdge}, {westEdge, northHeight, northEdge},
                        {westEdge, height, northEdge}, {eastEdge, height, northEdge});
                }
                const float southHeight = elevations[south + 2][east + 1];
                if (southHeight < height) {
                    appendQuad({westEdge, southHeight, southEdge}, {eastEdge, southHeight, southEdge},
                        {eastEdge, height, southEdge}, {westEdge, height, southEdge});
                }
            }
        }
    }
    const auto shape = JPH::MeshShapeSettings(triangles).Create();
    if (shape.HasError()) throw std::runtime_error(shape.GetError().c_str());
    return shape.Get();
}

} // namespace derivean::engine::surfaceExplorer
