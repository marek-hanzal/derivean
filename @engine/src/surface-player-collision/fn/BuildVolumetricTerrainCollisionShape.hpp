#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>

#include <bit>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace derivean::engine::surfaceExplorer {

struct VolumetricTerrainCollisionShapeResult {
    JPH::RefConst<JPH::Shape> shape{};
    glm::dvec3 bodyOriginMeters{};
    std::size_t brickShapeCount = 0U;
};

using VolumetricBrickShapeCache =
    std::unordered_map<surfaceVolumetricTerrain::VolumetricTerrainBrickKey, JPH::RefConst<JPH::Shape>,
                       surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash>;

namespace detail {

struct EncodedVolumetricVertexPosition {
    std::uint32_t bitsEast = 0U;
    std::uint32_t bitsElevation = 0U;
    std::uint32_t bitsSouth = 0U;

    [[nodiscard]] friend bool operator==(const EncodedVolumetricVertexPosition&,
                                         const EncodedVolumetricVertexPosition&) noexcept = default;
};

struct EncodedVolumetricVertexPositionHash {
    [[nodiscard]] std::size_t operator()(const EncodedVolumetricVertexPosition& key) const noexcept {
        constexpr std::uint64_t goldenMix = 0x9E3779B97F4A7C15ULL;
        std::uint64_t state = static_cast<std::uint64_t>(key.bitsEast);
        state ^= static_cast<std::uint64_t>(key.bitsElevation) + goldenMix + (state << 6U) + (state >> 2U);
        state ^= static_cast<std::uint64_t>(key.bitsSouth) + goldenMix + (state << 6U) + (state >> 2U);
        return static_cast<std::size_t>(state);
    }
};

[[nodiscard]] inline std::uint32_t encodeCanonicalFloatBits(float value) noexcept {
    return value == 0.0f ? 0U : std::bit_cast<std::uint32_t>(value);
}

[[nodiscard]] inline JPH::RefConst<JPH::Shape> buildSingleVolumetricBrickCollisionShape(
    const surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& brickMesh) {
    if (!brickMesh.valid || brickMesh.empty || brickMesh.vertices.empty() || brickMesh.triangleIndices.size() < 3U) {
        return nullptr;
    }

    const double originEast = static_cast<double>(brickMesh.key.originEastMeters);
    const double originElevation = static_cast<double>(brickMesh.key.originElevationMeters);
    const double originSouth = static_cast<double>(brickMesh.key.originSouthMeters);

    JPH::VertexList localVertices;
    JPH::IndexedTriangleList localTriangles;
    localVertices.reserve(brickMesh.vertices.size());
    localTriangles.reserve(brickMesh.triangleIndices.size() / 3U);

    std::unordered_map<EncodedVolumetricVertexPosition, JPH::uint32, EncodedVolumetricVertexPositionHash> vertexLookup;
    vertexLookup.reserve(brickMesh.vertices.size());
    std::vector<JPH::uint32> remappedIndices(brickMesh.vertices.size(), 0U);

    for (std::size_t vertexIndex = 0U; vertexIndex < brickMesh.vertices.size(); ++vertexIndex) {
        const glm::vec3 chartPosition = brickMesh.vertices[vertexIndex].positionChartMeters;
        const EncodedVolumetricVertexPosition positionKey{
            .bitsEast = encodeCanonicalFloatBits(chartPosition.x),
            .bitsElevation = encodeCanonicalFloatBits(chartPosition.y),
            .bitsSouth = encodeCanonicalFloatBits(chartPosition.z),
        };
        const auto [iterator, inserted] =
            vertexLookup.emplace(positionKey, static_cast<JPH::uint32>(localVertices.size()));
        if (inserted) {
            localVertices.emplace_back(static_cast<float>(static_cast<double>(chartPosition.x) - originEast),
                                       static_cast<float>(static_cast<double>(chartPosition.y) - originElevation),
                                       static_cast<float>(static_cast<double>(chartPosition.z) - originSouth));
        }
        remappedIndices[vertexIndex] = iterator->second;
    }

    for (std::size_t indexOffset = 0U; indexOffset + 2U < brickMesh.triangleIndices.size(); indexOffset += 3U) {
        const std::uint32_t sourceZero = brickMesh.triangleIndices[indexOffset];
        const std::uint32_t sourceOne = brickMesh.triangleIndices[indexOffset + 1U];
        const std::uint32_t sourceTwo = brickMesh.triangleIndices[indexOffset + 2U];
        if (sourceZero >= brickMesh.vertices.size() || sourceOne >= brickMesh.vertices.size() ||
            sourceTwo >= brickMesh.vertices.size()) {
            continue;
        }
        const JPH::uint32 mergedZero = remappedIndices[sourceZero];
        const JPH::uint32 mergedOne = remappedIndices[sourceOne];
        const JPH::uint32 mergedTwo = remappedIndices[sourceTwo];
        if (mergedZero == mergedOne || mergedOne == mergedTwo || mergedTwo == mergedZero) {
            continue;
        }
        const JPH::Vec3 cornerZero{localVertices[mergedZero]};
        const JPH::Vec3 cornerOne{localVertices[mergedOne]};
        const JPH::Vec3 cornerTwo{localVertices[mergedTwo]};
        if ((cornerOne - cornerZero).Cross(cornerTwo - cornerZero).LengthSq() <= 1.0e-12f) {
            continue;
        }
        localTriangles.emplace_back(mergedZero, mergedOne, mergedTwo);
    }

    if (localTriangles.empty()) {
        return nullptr;
    }
    const auto createdShape = JPH::MeshShapeSettings(localVertices, localTriangles).Create();
    if (createdShape.HasError()) {
        throw std::runtime_error(createdShape.GetError().c_str());
    }
    return createdShape.Get();
}

} // namespace detail

// Assembles a StaticCompoundShape from per-brick cached MeshShapes in chart coordinates (East=+X, Elevation=+Y,
// South=+Z), matching BuildSurfaceCollisionMesh's outward normal winding so boundary crossings reuse cached shapes.
[[nodiscard]] inline VolumetricTerrainCollisionShapeResult buildVolumetricTerrainCollisionShape(
    std::span<const std::shared_ptr<const surfaceVolumetricTerrain::VolumetricTerrainBrickMesh>> residentBricks,
    glm::dvec3 bodyOriginMeters, VolumetricBrickShapeCache& shapeCacheInOut, std::size_t maximumCachedBrickShapes,
    JPH::TempAllocator& allocator, core::WorkQueue* workQueue = nullptr) {
    VolumetricTerrainCollisionShapeResult result{.bodyOriginMeters = bodyOriginMeters};
    if (residentBricks.empty()) {
        return result;
    }
    if (shapeCacheInOut.size() > maximumCachedBrickShapes) {
        shapeCacheInOut.clear();
    }

    std::vector<const surfaceVolumetricTerrain::VolumetricTerrainBrickMesh*> uncachedBricks;
    uncachedBricks.reserve(residentBricks.size());
    for (const auto& brickMesh : residentBricks) {
        if (brickMesh && brickMesh->valid && !brickMesh->empty && !shapeCacheInOut.contains(brickMesh->key)) {
            uncachedBricks.push_back(brickMesh.get());
        }
    }
    if (!uncachedBricks.empty()) {
        std::vector<JPH::RefConst<JPH::Shape>> builtShapes(uncachedBricks.size());
        const auto buildEntry = [&](std::size_t entryIndex) {
            builtShapes[entryIndex] = detail::buildSingleVolumetricBrickCollisionShape(*uncachedBricks[entryIndex]);
        };
        if (workQueue != nullptr && uncachedBricks.size() >= 2U) {
            workQueue->runBatch(uncachedBricks.size(), buildEntry);
        } else {
            for (std::size_t entryIndex = 0U; entryIndex < uncachedBricks.size(); ++entryIndex) {
                buildEntry(entryIndex);
            }
        }
        for (std::size_t entryIndex = 0U; entryIndex < uncachedBricks.size(); ++entryIndex) {
            shapeCacheInOut.emplace(uncachedBricks[entryIndex]->key, std::move(builtShapes[entryIndex]));
        }
    }

    JPH::StaticCompoundShapeSettings compoundSettings;
    for (const auto& brickMesh : residentBricks) {
        if (!brickMesh || !brickMesh->valid || brickMesh->empty) {
            continue;
        }
        const auto iterator = shapeCacheInOut.find(brickMesh->key);
        if (iterator == shapeCacheInOut.end() || !iterator->second) {
            continue;
        }
        const JPH::Vec3 relativeOffset{
            static_cast<float>(static_cast<double>(brickMesh->key.originEastMeters) - bodyOriginMeters.x),
            static_cast<float>(static_cast<double>(brickMesh->key.originElevationMeters) - bodyOriginMeters.y),
            static_cast<float>(static_cast<double>(brickMesh->key.originSouthMeters) - bodyOriginMeters.z),
        };
        compoundSettings.AddShape(relativeOffset, JPH::Quat::sIdentity(), iterator->second);
        ++result.brickShapeCount;
    }

    if (result.brickShapeCount == 0U) {
        return result;
    }
    const auto createdCompound = compoundSettings.Create(allocator);
    if (createdCompound.HasError()) {
        throw std::runtime_error(createdCompound.GetError().c_str());
    }
    result.shape = createdCompound.Get();
    return result;
}

} // namespace derivean::engine::surfaceExplorer
