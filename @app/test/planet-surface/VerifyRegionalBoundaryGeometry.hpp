#pragma once

#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/ShapeCast.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyRegionalBoundaryGeometry(engine::surfaceExplorer::SurfaceExplorer player,
                                                         const engine::surfaceExplorer::SurfaceRelief& relief,
                                                         const glm::dvec3& towardHigher, const glm::dvec3& tangent,
                                                         double lowerGround, double upperGround) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    constexpr double surfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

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

[[nodiscard]] inline bool verifyEmptyGridFallbackAndBoundaryVoxelTieAgreement() {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    constexpr double surfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto raycastRoofHeight = [](const JPH::RefConst<JPH::Shape>& shape, float localX, float localZ) -> double {
        const JPH::RayCast ray{{localX, 100.0f, localZ}, {0.0f, -200.0f, 0.0f}};
        JPH::RayCastResult hit{};
        if (!shape->CastRay(ray, JPH::SubShapeIDCreator{}, hit)) {
            return -1.0e9;
        }
        return static_cast<double>(ray.GetPointOnRay(hit.mFraction).GetY());
    };

    // 1. Zero-cell grid fallback must use relief.reference across grounding, Jolt collision, and terrain geometry.
    const auto emptyGrid = std::make_shared<simulation::sphere::VoronoiSphereGrid>();
    const SurfaceVoxelColumn referenceColumn = makeSurfaceVoxelColumn(4.0);
    const std::array<SurfaceRelief, 2> emptyCases{{
        {.reference = referenceColumn, .planetaryCells = buildPlanetarySurfaceRelief(emptyGrid)},
        {.reference = referenceColumn,
         .planetaryCells = PlanetarySurfaceRelief{.grid = emptyGrid, .cellColumns = {}, .isUniformElevation = true}},
    }};
    const auto fallbackPlayer = placeSurfaceExplorer({1.0, 0.0, 0.0});
    const simulation::secularThermal::SecularThermalPlanetState emptySecular{};
    const simulation::astronomy::PlanetaryAstronomyState defaultAstronomy{};
    const std::array<glm::vec4, 1> singleChunk{{{-2.0f, -2.0f, 2.0f, 0.0f}}};
    for (const SurfaceRelief& relief : emptyCases) {
        const double ground = readSurfaceExplorerGroundElevationMeters(fallbackPlayer, surfaceRadiusMeters, &relief);
        const auto probed = buildProbedPlanetCell({1.0, 0.0, 0.0}, emptySecular, &relief, {}, defaultAstronomy);
        const auto shape = buildSurfaceCollisionTile(fallbackPlayer, &relief, surfaceRadiusMeters, {0, 0});
        const double collisionHeight = raycastRoofHeight(shape, 0.5f, 0.5f);
        RegionalSurfaceGeometry geometry;
        PlanetSurfaceUniforms uniforms{};
        buildRegionalSurfaceGeometry(geometry, uniforms, singleChunk, fallbackPlayer, surfaceRadiusMeters, &relief);
        if (ground != 4.0 || probed.elevationMeters != 4.0 || std::abs(collisionHeight - 4.0) > 1.0e-3 ||
            geometry.chunkCount != 1U || geometry.drawWords[1U].x != 4.0f) {
            return false;
        }
    }

    // 2. Exact Voronoi bisector voxel with unequal adjacent cell heights must agree across grounding, Jolt, and render.
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, surfaceRadiusMeters);
    const auto& edge = grid->edges.front();
    const auto toVector3Double = [](simulation::math::Vector3Double value) {
        return glm::dvec3{value.coordinateX, value.coordinateY, value.coordinateZ};
    };
    const glm::dvec3 firstDirection = toVector3Double(grid->cellDirections[edge.firstCellIndex]);
    const glm::dvec3 secondDirection = toVector3Double(grid->cellDirections[edge.secondCellIndex]);
    const glm::dvec3 edgeMidpoint = glm::normalize(firstDirection + secondDirection);
    const glm::dvec3 edgeNormal = glm::normalize(secondDirection - firstDirection);
    const glm::dvec3 edgeTangent = glm::normalize(glm::cross(edgeMidpoint, edgeNormal));

    SurfaceExplorer tiePlayer = placeSurfaceExplorer(edgeMidpoint);
    tiePlayer.east = glm::normalize(edgeTangent + edgeNormal);
    tiePlayer.south = glm::cross(tiePlayer.east, tiePlayer.up);
    tiePlayer.chartMeters = readSurfaceVoxelCellCenterMeters({0, -1});

    SurfaceRelief tieRelief{.planetaryCells = buildPlanetarySurfaceRelief(grid)};
    tieRelief.planetaryCells->cellColumns[edge.firstCellIndex] = makeSurfaceVoxelColumn(-12.0);
    tieRelief.planetaryCells->cellColumns[edge.secondCellIndex] = makeSurfaceVoxelColumn(6.0);
    refreshPlanetarySurfaceReliefBounds(*tieRelief.planetaryCells);

    const double groundTie = readSurfaceExplorerGroundElevationMeters(tiePlayer, surfaceRadiusMeters, &tieRelief);
    constexpr int chunkCells = static_cast<int>(cellsPerSurfaceChunkSide);
    constexpr float voxelSize = 1.0f / static_cast<float>(surfaceCellsPerMeter);
    const auto collisionShape = buildSurfaceCollisionTile(tiePlayer, &tieRelief, surfaceRadiusMeters, {0, -chunkCells});
    const double joltTie =
        raycastRoofHeight(collisionShape, 0.5f * voxelSize, (static_cast<float>(chunkCells - 1) + 0.5f) * voxelSize);

    const auto readChunkRoofElevation = [&](const std::array<glm::vec4, 2>& orderedChunks) -> double {
        RegionalSurfaceGeometry geometry;
        PlanetSurfaceUniforms uniforms{};
        buildRegionalSurfaceGeometry(geometry, uniforms, orderedChunks, tiePlayer, surfaceRadiusMeters, &tieRelief);
        for (std::size_t mixedIndex = 0U; mixedIndex < geometry.mixedChunkCount; ++mixedIndex) {
            const std::size_t baseWord = uniforms.regionalGeometry.z + mixedIndex * mixedSurfaceChunkDrawWords;
            const glm::vec4 chunk = geometry.drawWords[baseWord];
            if (chunk.x == 0.0f && chunk.y == -2.0f) {
                const std::size_t voxelIndex = static_cast<std::size_t>(chunkCells - 1) * cellsPerSurfaceChunkSide;
                return static_cast<double>(geometry.drawWords[baseWord + 1U + voxelIndex / 4U][voxelIndex % 4U]);
            }
        }
        return -1.0e9;
    };
    const double renderFromWestHint = readChunkRoofElevation({{{-2.0f, -2.0f, 2.0f, 0.0f}, {0.0f, -2.0f, 2.0f, 0.0f}}});
    const double renderFromEastHint = readChunkRoofElevation({{{2.0f, -2.0f, 2.0f, 0.0f}, {0.0f, -2.0f, 2.0f, 0.0f}}});
    return (groundTie == -12.0 || groundTie == 6.0) && std::abs(joltTie - groundTie) < 1.0e-3 &&
           renderFromWestHint == groundTie && renderFromEastHint == groundTie;
}

} // namespace derivean::application::test
