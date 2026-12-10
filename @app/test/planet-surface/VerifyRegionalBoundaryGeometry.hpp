#pragma once

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyRegionalBoundaryGeometry(engine::surfaceExplorer::SurfaceExplorer player,
                                                         const engine::surfaceExplorer::SurfaceRelief& relief,
                                                         const glm::dvec3& towardHigher, const glm::dvec3& tangent,
                                                         double lowerGround, double upperGround) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::postImpact;
    using namespace render::world;

    player.east = glm::normalize(towardHigher + tangent);
    player.south = glm::cross(player.east, player.up);
    const std::array<glm::vec4, 4> chunks{{
        {-2.0f, -2.0f, 2.0f, 0.0f},
        {0.0f, -2.0f, 2.0f, 0.0f},
        {-2.0f, 0.0f, 2.0f, 0.0f},
        {0.0f, 0.0f, 2.0f, 0.0f},
    }};
    RegionalSurfaceGeometry geometry;
    PlanetSurfaceUniforms uniforms{};
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, player, surfaceRadiusMeters, &relief);
    if (geometry.mixedChunkCount == 0U || geometry.chunkCount + geometry.mixedChunkCount != chunks.size() ||
        geometry.drawWords.size() != uniforms.regionalGeometry.x + geometry.wallCount * surfaceWallDrawWords) {
        return false;
    }

    constexpr std::size_t cellsPerSide = cellsPerSurfaceChunkSide;
    constexpr double spacing = 1.0 / surfaceCellsPerMeter;
    bool sawLower = false;
    bool sawUpper = false;
    for (std::size_t index = 0U; index < geometry.mixedChunkCount; ++index) {
        const auto start = uniforms.regionalGeometry.z + index * mixedSurfaceChunkDrawWords;
        const auto roof = geometry.drawWords[start];
        for (std::size_t cell = 0U; cell < cellsPerSide * cellsPerSide; ++cell) {
            const float top = geometry.drawWords[start + 1U + cell / 4U][cell % 4U];
            for (double offset : {0.05, 0.95}) {
                player.chartMeters =
                    glm::dvec2(roof) + spacing * glm::dvec2(cell % cellsPerSide + offset, cell / cellsPerSide + offset);
                if (readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief) != top) {
                    return false;
                }
            }
            sawLower |= top == lowerGround;
            sawUpper |= top == upperGround;
        }
    }

    bool eastFace = false;
    bool southFace = false;
    for (std::size_t index = uniforms.regionalGeometry.x; index < geometry.drawWords.size();
         index += surfaceWallDrawWords) {
        const auto edgeMeters = glm::dvec4(geometry.drawWords[index]);
        const glm::dvec2 start{edgeMeters.x, edgeMeters.y};
        const glm::dvec2 end{edgeMeters.z, edgeMeters.w};
        const glm::dvec2 edge = end - start;
        if (glm::length(edge) != spacing || (edge.x != 0.0 && edge.y != 0.0) ||
            start / spacing != glm::floor(start / spacing) || end / spacing != glm::floor(end / spacing)) {
            return false;
        }
        const auto across = glm::dvec2{-edge.y, edge.x} * 0.25;
        const auto midpoint = 0.5 * (start + end);
        player.chartMeters = midpoint + across;
        const double firstGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief);
        player.chartMeters = midpoint - across;
        const double secondGround = readSurfaceExplorerGroundElevationMeters(player, surfaceRadiusMeters, &relief);
        const auto [lower, upper] = std::minmax(firstGround, secondGround);
        if (lower != lowerGround || upper != upperGround || geometry.drawWords[index + 2U].x != lower ||
            geometry.drawWords[index + 2U].y != upper) {
            return false;
        }
        eastFace |= edge.x == 0.0;
        southFace |= edge.y == 0.0;
    }
    return sawLower && sawUpper && eastFace && southFace;
}

} // namespace derivean::application::test
