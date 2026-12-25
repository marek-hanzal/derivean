#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/service/RockFormationMeshCache.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

// Builds a compound Jolt MeshShape covering the active 3x3 neighborhood of 16 m rock-formation tiles around
// centerTile using the exact authoritative LOD0 dual-contoured meshes. Returns null immediately outside provinces.
[[nodiscard]] inline JPH::RefConst<JPH::Shape> buildRockFormationCollisionShape(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 centerTile,
    surfaceRockFormations::RockFormationMeshCache& cache, JPH::TempAllocator& allocator) {
    using namespace surfaceRockFormations;
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ||
        !relief->planetaryCells->processFields.valid || !(radiusMeters > 0.0)) {
        return nullptr;
    }

    const PlanetarySurfaceRelief& planetary = *relief->planetaryCells;
    constexpr int reach = rockFormationCollisionNeighborhoodReachTiles;
    const glm::dvec2 neighborhoodMinimum =
        glm::dvec2(centerTile - glm::ivec2{reach, reach}) * rockFormationTileSizeMeters;
    const glm::dvec2 neighborhoodMaximum =
        glm::dvec2(centerTile + glm::ivec2{reach + 1, reach + 1}) * rockFormationTileSizeMeters;

    thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalCraters{};
    SingleDelaunayTriangleRegion sharedTriangle{};
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, neighborhoodMinimum, neighborhoodMaximum,
                                    regionalCraters, &triangleHint, &sharedTriangle, 0U);
    const SingleDelaunayTriangleRegion* activeTriangle = sharedTriangle.valid ? &sharedTriangle : nullptr;

    JPH::StaticCompoundShapeSettings compoundSettings;
    std::uint32_t addedSubShapeCount = 0U;
    for (int offsetZ = -reach; offsetZ <= reach; ++offsetZ) {
        for (int offsetX = -reach; offsetX <= reach; ++offsetX) {
            const glm::ivec2 tileCoordinates = centerTile + glm::ivec2{offsetX, offsetZ};
            const glm::dvec2 tileOrigin = glm::dvec2(tileCoordinates) * rockFormationTileSizeMeters;
            if (!doesRockFormationTileActivate(explorer, planetary, radiusMeters, tileOrigin, &triangleHint,
                                               activeTriangle)) {
                continue;
            }
            const RockFormationTileKey tileKey{
                .tileIndexX = tileCoordinates.x,
                .tileIndexZ = tileCoordinates.y,
                .levelOfDetail = 0U,
                .planetRevision = relief->baseRevision,
            };
            const auto tileMesh = cache.acquireTileSynchronously(explorer, planetary, radiusMeters, tileKey);
            if (!tileMesh || !tileMesh->hasGeometry()) {
                continue;
            }

            JPH::VertexList vertices;
            vertices.reserve(tileMesh->chartPositionsMeters.size());
            for (const glm::dvec3& position : tileMesh->chartPositionsMeters) {
                vertices.emplace_back(static_cast<float>(position.x - tileOrigin.x), static_cast<float>(position.y),
                                      static_cast<float>(position.z - tileOrigin.y));
            }
            JPH::IndexedTriangleList triangles;
            const std::size_t triangleCount = tileMesh->triangleIndices.size() / 3U;
            triangles.reserve(triangleCount);
            const std::size_t vertexCount = vertices.size();
            for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
                const std::uint32_t indexZero = tileMesh->triangleIndices[triangleIndex * 3U + 0U];
                const std::uint32_t indexOne = tileMesh->triangleIndices[triangleIndex * 3U + 1U];
                const std::uint32_t indexTwo = tileMesh->triangleIndices[triangleIndex * 3U + 2U];
                if (indexZero >= vertexCount || indexOne >= vertexCount || indexTwo >= vertexCount ||
                    indexZero == indexOne || indexOne == indexTwo || indexTwo == indexZero) {
                    continue;
                }
                triangles.emplace_back(indexZero, indexOne, indexTwo);
            }
            if (triangles.empty()) {
                continue;
            }
            const auto meshResult = JPH::MeshShapeSettings(vertices, triangles).Create();
            if (meshResult.HasError()) {
                throw std::runtime_error(meshResult.GetError().c_str());
            }
            compoundSettings.AddShape({static_cast<float>(offsetX) * static_cast<float>(rockFormationTileSizeMeters),
                                       0.0f,
                                       static_cast<float>(offsetZ) * static_cast<float>(rockFormationTileSizeMeters)},
                                      JPH::Quat::sIdentity(), meshResult.Get());
            ++addedSubShapeCount;
        }
    }

    if (addedSubShapeCount == 0U) {
        return nullptr;
    }
    const auto compoundResult = compoundSettings.Create(allocator);
    if (compoundResult.HasError()) {
        throw std::runtime_error(compoundResult.GetError().c_str());
    }
    return compoundResult.Get();
}

} // namespace derivean::engine::surfaceExplorer
