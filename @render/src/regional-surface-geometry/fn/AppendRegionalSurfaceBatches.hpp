#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SurfaceChunkSampling.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::world {

inline void clearRegionalSurfaceBatch(RegionalSurfaceGeometry& geometry) {
    geometry.drawWords.clear();
    geometry.transitionRoofScratch.clear();
    geometry.mixedRoofScratch.clear();
    geometry.heightfieldRoofScratch.clear();
    geometry.gapScratch.clear();
    geometry.wallScratch.clear();
    geometry.farWallScratch.clear();
    geometry.waterSurfaceScratch.clear();
    geometry.waterVoxelRoofScratch.clear();
    geometry.waterWallScratch.clear();
    geometry.chunkCount = geometry.transitionChunkCount = geometry.mixedChunkCount = geometry.heightfieldChunkCount =
        0U;
    geometry.gapCount = geometry.wallCount = 0U;
    geometry.waterSurfaceChunkCount = geometry.waterVoxelRoofChunkCount = geometry.waterWallCount = 0U;
}

inline std::uint32_t appendRegionalSurfaceRecords(std::vector<glm::vec4>& destination,
                                                  const std::vector<glm::vec4>& records) {
    const auto offset = static_cast<std::uint32_t>(destination.size());
    destination.insert(destination.end(), records.begin(), records.end());
    return offset;
}

inline void appendRegionalSurfaceBatch(RegionalSurfaceGeometry& geometry, const RegionalSurfaceGeometry& batch) {
    appendRegionalSurfaceRecords(geometry.drawWords, batch.drawWords);
    appendRegionalSurfaceRecords(geometry.transitionRoofScratch, batch.transitionRoofScratch);
    appendRegionalSurfaceRecords(geometry.mixedRoofScratch, batch.mixedRoofScratch);
    appendRegionalSurfaceRecords(geometry.heightfieldRoofScratch, batch.heightfieldRoofScratch);
    appendRegionalSurfaceRecords(geometry.gapScratch, batch.gapScratch);
    appendRegionalSurfaceRecords(geometry.wallScratch, batch.wallScratch);
    appendRegionalSurfaceRecords(geometry.farWallScratch, batch.farWallScratch);
    appendRegionalSurfaceRecords(geometry.waterSurfaceScratch, batch.waterSurfaceScratch);
    appendRegionalSurfaceRecords(geometry.waterVoxelRoofScratch, batch.waterVoxelRoofScratch);
    appendRegionalSurfaceRecords(geometry.waterWallScratch, batch.waterWallScratch);
    geometry.chunkCount += batch.chunkCount;
    geometry.transitionChunkCount += batch.transitionChunkCount;
    geometry.mixedChunkCount += batch.mixedChunkCount;
    geometry.heightfieldChunkCount += batch.heightfieldChunkCount;
}

template <typename PlanChunk, typename AppendChunk>
void appendRegionalSurfaceBatches(RegionalSurfaceGeometry& geometry, std::span<const glm::vec4> chunks,
                                  const PlanChunk& planChunk, const AppendChunk& appendChunk,
                                  core::WorkQueue* workQueue, std::vector<RegionalSurfaceGeometry>& scratchBatches) {
    constexpr std::size_t minimumParallelDetailedChunks = 16U;
    constexpr std::size_t maximumParallelBatches = 32U;

    if (workQueue == nullptr || chunks.size() < minimumParallelDetailedChunks) {
        for (const auto chunk : chunks) {
            appendChunk(geometry, planChunk(chunk));
        }
        return;
    }

    std::vector<SurfaceChunkSampling> plan;
    plan.reserve(chunks.size());
    std::size_t detailedCount = 0U;
    for (const auto chunk : chunks) {
        const auto& sampling = plan.emplace_back(planChunk(chunk));
        detailedCount += !sampling.uniformCell.has_value();
    }

    if (detailedCount < minimumParallelDetailedChunks) {
        for (const auto& sampling : plan) {
            appendChunk(geometry, sampling);
        }
        return;
    }

    const std::size_t targetBatchCount = std::clamp<std::size_t>(detailedCount / 8U, 2U, maximumParallelBatches);
    std::vector<std::span<const SurfaceChunkSampling>> slices;
    slices.reserve(targetBatchCount);
    std::span<const SurfaceChunkSampling> remaining = plan;
    std::size_t remainingDetailed = detailedCount;
    for (std::size_t batchIndex = 0U; batchIndex < targetBatchCount && !remaining.empty(); ++batchIndex) {
        const std::size_t batchesLeft = targetBatchCount - batchIndex;
        if (batchesLeft == 1U || remainingDetailed == 0U) {
            slices.push_back(remaining);
            remaining = {};
            break;
        }
        const std::size_t desiredDetailed = std::max<std::size_t>(1U, remainingDetailed / batchesLeft);
        std::size_t endIndex = 0U;
        std::size_t collectedDetailed = 0U;
        while (endIndex < remaining.size() && collectedDetailed < desiredDetailed) {
            collectedDetailed += !remaining[endIndex++].uniformCell.has_value();
        }
        slices.push_back(remaining.first(endIndex));
        remaining = remaining.subspan(endIndex);
        remainingDetailed -= collectedDetailed;
    }

    if (scratchBatches.size() < slices.size()) {
        scratchBatches.resize(slices.size());
    }
    for (std::size_t sliceIndex = 0U; sliceIndex < slices.size(); ++sliceIndex) {
        clearRegionalSurfaceBatch(scratchBatches[sliceIndex]);
    }

    workQueue->runBatch(slices.size(), [&](std::size_t sliceIndex) {
        auto& target = scratchBatches[sliceIndex];
        for (const auto& sampling : slices[sliceIndex]) {
            appendChunk(target, sampling);
        }
    });

    for (std::size_t sliceIndex = 0U; sliceIndex < slices.size(); ++sliceIndex) {
        appendRegionalSurfaceBatch(geometry, scratchBatches[sliceIndex]);
    }
}

} // namespace derivean::render::world
