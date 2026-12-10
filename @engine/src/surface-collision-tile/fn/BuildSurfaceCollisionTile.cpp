#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>

#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

namespace {

[[nodiscard]] std::optional<float> findUniformElevation(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                        double radiusMeters, glm::ivec2 minimumCell) {
    if (!relief) {
        return 0.0f;
    }
    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference));
    }
    const auto& planetary = *relief->planetaryCells;
    if (planetary.isUniformElevation) {
        return static_cast<float>(surfaceVoxelColumnElevationMeters(planetary.cellColumns.front()));
    }
    constexpr int width = static_cast<int>(cellsPerSurfaceChunkSide);
    const auto worldCorner = [&](int east, int south) {
        const auto chart = glm::dvec2(minimumCell + glm::ivec2{east, south}) / (radiusMeters * surfaceCellsPerMeter);
        return glm::normalize(surfaceDirectionToWorld(explorer, {chart.x, 1.0, chart.y}));
    };
    const std::array corners{worldCorner(-1, -1), worldCorner(width + 1, -1), worldCorner(-1, width + 1),
                             worldCorner(width + 1, width + 1)};
    std::uint32_t hintTriangleIndex = 0U;
    const auto cellAt = [&](glm::dvec3 direction) {
        return simulation::sphere::locateDelaunayBarycentricWithHint(
                   *planetary.grid, {direction.x, direction.y, direction.z}, hintTriangleIndex)
            .nearestCellIndex;
    };
    const std::uint32_t firstCell = cellAt(corners.front());
    // A spherical Voronoi cell is convex (an intersection of half-spaces through the sphere center).
    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        if (cellAt(corners[cornerIndex]) != firstCell) {
            return std::nullopt;
        }
    }
    return static_cast<float>(surfaceVoxelColumnElevationMeters(planetary.cellColumns[firstCell]));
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
    std::uint32_t hintTriangleIndex = 0U;
    const auto sampleElevation = [&](int east, int south) {
        if (!relief) {
            return 0.0f;
        }
        if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
            return static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference));
        }
        const auto& planetary = *relief->planetaryCells;
        const auto center = readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{east, south}) / radiusMeters;
        const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
        const std::uint32_t cellIndex = simulation::sphere::locateDelaunayBarycentricWithHint(
                                            *planetary.grid, {direction.x, direction.y, direction.z}, hintTriangleIndex)
                                            .nearestCellIndex;
        return static_cast<float>(surfaceVoxelColumnElevationMeters(planetary.cellColumns[cellIndex]));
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
        if (uniform) {
            uniformElevation = reference;
        }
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
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

} // namespace derivean::engine::surfaceExplorer
