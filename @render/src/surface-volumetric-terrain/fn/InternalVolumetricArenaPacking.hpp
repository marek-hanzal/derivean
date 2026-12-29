#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainGpuArenaTransfer.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world::detail {

struct PackedVolumetricUploadBatch {
    std::vector<PackedVolumetricBrickPayload> payloads;
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    bool deferredAnyActiveMesh = false;
};

[[nodiscard]] inline std::size_t computePackedVolumetricPayloadBytes(
    const PackedVolumetricBrickPayload& payload) noexcept {
    return payload.vertices.size() * sizeof(VolumetricTerrainGpuVertex) +
           payload.paddedIndices.size() * sizeof(std::uint16_t);
}

[[nodiscard]] inline bool isVolumetricUploadPackingBudgetExhausted(std::chrono::steady_clock::time_point uploadStarted,
                                                                   double gpuUploadBudgetMilliseconds) noexcept {
    if (!(gpuUploadBudgetMilliseconds >= 0.0)) {
        return false;
    }
    if (gpuUploadBudgetMilliseconds <= 0.0) {
        return true;
    }
    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    return elapsedMilliseconds >= gpuUploadBudgetMilliseconds * 0.65;
}

[[nodiscard]] inline PackedVolumetricUploadBatch collectBudgetedVolumetricSnapshotPayloads(
    const VolumetricTerrainGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh>> activeMeshes,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache, double planetRadiusMeters,
    std::uint64_t currentFrameNumber, std::size_t maximumUploadBytesPerFrame, double gpuUploadBudgetMilliseconds,
    std::chrono::steady_clock::time_point uploadStarted) {
    PackedVolumetricUploadBatch batch{};
    batch.payloads.reserve(activeMeshes.size() + arenaState.residentBricks.size());
    std::unordered_set<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey,
                       engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash>
        includedKeys;
    includedKeys.reserve(activeMeshes.size() + arenaState.residentBricks.size());
    const bool enforceByteLimit = maximumUploadBytesPerFrame > 0U;
    std::size_t stalePackedBytes = 0U;

    const auto tryAppendMesh = [&](const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& mesh,
                                   std::uint64_t lastUsedFrame, bool isActiveMesh, bool staleContent) {
        if (batch.payloads.size() >= volumetricGpuBrickMaximumResidentCount || !includedKeys.insert(mesh.key).second) {
            return;
        }
        // Never discard active visible bricks mid-compaction due to progressive byte/time caps; only gate optional
        // stale-grace carry-over bricks so compaction snapshots keep 100% of visible Band A terrain intact.
        if (!isActiveMesh && !batch.payloads.empty() &&
            isVolumetricUploadPackingBudgetExhausted(uploadStarted, gpuUploadBudgetMilliseconds)) {
            return;
        }
        PackedVolumetricBrickPayload payload{};
        if (!buildPackedVolumetricBrickPayload(mesh, planetRadiusMeters, lastUsedFrame, payload, staleContent)) {
            return;
        }
        const std::size_t payloadBytes = computePackedVolumetricPayloadBytes(payload);
        if (!isActiveMesh && !batch.payloads.empty() && enforceByteLimit &&
            stalePackedBytes + payloadBytes > maximumUploadBytesPerFrame) {
            return;
        }
        const auto nextVertices = batch.totalVertices + static_cast<std::uint32_t>(payload.vertices.size());
        const auto nextIndices = batch.totalPaddedIndices + static_cast<std::uint32_t>(payload.paddedIndices.size());
        if (nextVertices > volumetricMaximumVertexArenaCount || nextIndices > volumetricMaximumIndexArenaCount) {
            batch.deferredAnyActiveMesh = batch.deferredAnyActiveMesh || isActiveMesh;
            return;
        }
        batch.totalVertices = nextVertices;
        batch.totalPaddedIndices = nextIndices;
        if (!isActiveMesh) {
            stalePackedBytes += payloadBytes;
        }
        batch.payloads.push_back(std::move(payload));
    };

    for (const auto& activeMesh : activeMeshes) {
        if (activeMesh && activeMesh->valid && !activeMesh->empty) {
            tryAppendMesh(*activeMesh, currentFrameNumber, true, false);
        }
    }
    if (!batch.deferredAnyActiveMesh) {
        for (const auto& [brickKey, slot] : arenaState.residentBricks) {
            if (!slot.staleContent && currentFrameNumber >= slot.lastUsedFrame + volumetricGpuBrickStaleGraceFrames) {
                continue;
            }
            if (const auto residentMesh = brickCache.findResidentBrick(brickKey);
                residentMesh && residentMesh->valid && !residentMesh->empty) {
                tryAppendMesh(*residentMesh, slot.lastUsedFrame, false, false);
            } else if (slot.staleContent) {
                if (const auto retainedIterator = arenaState.retainedStaleMeshes.find(brickKey);
                    retainedIterator != arenaState.retainedStaleMeshes.end() && retainedIterator->second &&
                    retainedIterator->second->valid && !retainedIterator->second->empty) {
                    tryAppendMesh(*retainedIterator->second, slot.lastUsedFrame, true, true);
                }
            }
        }
    }
    return batch;
}

[[nodiscard]] inline PackedVolumetricUploadBatch collectBudgetedVolumetricIncrementalPayloads(
    VolumetricTerrainGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh>> activeMeshes,
    double planetRadiusMeters, std::uint64_t currentFrameNumber, std::size_t maximumUploadBytesPerFrame,
    double gpuUploadBudgetMilliseconds, std::chrono::steady_clock::time_point uploadStarted) {
    PackedVolumetricUploadBatch batch{};
    const bool enforceByteLimit = maximumUploadBytesPerFrame > 0U;
    const bool enforceTimeLimit = gpuUploadBudgetMilliseconds >= 0.0;
    std::size_t packedBytes = 0U;

    for (const auto& mesh : activeMeshes) {
        if (!mesh || !mesh->valid || mesh->empty) {
            continue;
        }
        if (const auto iterator = arenaState.residentBricks.find(mesh->key);
            iterator != arenaState.residentBricks.end()) {
            iterator->second.lastUsedFrame = currentFrameNumber;
            if (!iterator->second.staleContent) {
                continue;
            }
        }
        if (enforceTimeLimit && gpuUploadBudgetMilliseconds <= 0.0) {
            batch.deferredAnyActiveMesh = true;
            continue;
        }
        if (!batch.payloads.empty() &&
            isVolumetricUploadPackingBudgetExhausted(uploadStarted, gpuUploadBudgetMilliseconds)) {
            batch.deferredAnyActiveMesh = true;
            continue;
        }
        PackedVolumetricBrickPayload payload{};
        if (!buildPackedVolumetricBrickPayload(*mesh, planetRadiusMeters, currentFrameNumber, payload)) {
            continue;
        }
        const std::size_t payloadBytes = computePackedVolumetricPayloadBytes(payload);
        if (!batch.payloads.empty() && enforceByteLimit && packedBytes + payloadBytes > maximumUploadBytesPerFrame) {
            batch.deferredAnyActiveMesh = true;
            continue;
        }
        batch.totalVertices += static_cast<std::uint32_t>(payload.vertices.size());
        batch.totalPaddedIndices += static_cast<std::uint32_t>(payload.paddedIndices.size());
        packedBytes += payloadBytes;
        batch.payloads.push_back(std::move(payload));
    }
    return batch;
}

} // namespace derivean::render::world::detail
