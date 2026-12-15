#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/StaticSurfaceChunkSlice.hpp"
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
    geometry.gapScratch.clear();
    geometry.wallScratch.clear();
    geometry.farWallScratch.clear();
    geometry.chunkCount = geometry.transitionChunkCount = geometry.mixedChunkCount = 0U;
    geometry.gapCount = geometry.wallCount = 0U;
}

inline std::uint32_t appendRegionalSurfaceRecords(std::vector<glm::vec4>& destination,
                                                  const std::vector<glm::vec4>& records) {
    const auto offset = static_cast<std::uint32_t>(destination.size());
    destination.insert(destination.end(), records.begin(), records.end());
    return offset;
}

// Only the frame owner splits wall endpoints and assigns absolute draw offsets, after this ordered join.
inline void appendRegionalSurfaceBatch(RegionalSurfaceGeometry& geometry, const RegionalSurfaceGeometry& batch) {
    appendRegionalSurfaceRecords(geometry.drawWords, batch.drawWords);
    appendRegionalSurfaceRecords(geometry.transitionRoofScratch, batch.transitionRoofScratch);
    appendRegionalSurfaceRecords(geometry.mixedRoofScratch, batch.mixedRoofScratch);
    appendRegionalSurfaceRecords(geometry.gapScratch, batch.gapScratch);
    appendRegionalSurfaceRecords(geometry.wallScratch, batch.wallScratch);
    appendRegionalSurfaceRecords(geometry.farWallScratch, batch.farWallScratch);
    geometry.chunkCount += batch.chunkCount;
    geometry.transitionChunkCount += batch.transitionChunkCount;
    geometry.mixedChunkCount += batch.mixedChunkCount;
}

inline void offsetChunkSlice(StaticSurfaceChunkSlice& slice, const RegionalSurfaceGeometry& base) noexcept {
    slice.uniformRoofOffset += static_cast<std::uint32_t>(base.drawWords.size());
    slice.transitionRoofOffset += static_cast<std::uint32_t>(base.transitionRoofScratch.size());
    slice.mixedRoofOffset += static_cast<std::uint32_t>(base.mixedRoofScratch.size());
    slice.gapOffset += static_cast<std::uint32_t>(base.gapScratch.size());
    slice.nearWallOffset += static_cast<std::uint32_t>(base.wallScratch.size());
    slice.farWallOffset += static_cast<std::uint32_t>(base.farWallScratch.size());
}

template <typename AppendChunk>
void appendChunkRecordingSlice(RegionalSurfaceGeometry& target, const SurfaceChunkSampling& sampling,
                               const AppendChunk& appendChunk, std::vector<StaticSurfaceChunkSlice>* chunkSlicesOut) {
    if (chunkSlicesOut == nullptr) {
        appendChunk(target, sampling);
        return;
    }
    const std::uint32_t uniformStart = static_cast<std::uint32_t>(target.drawWords.size());
    const std::uint32_t transitionStart = static_cast<std::uint32_t>(target.transitionRoofScratch.size());
    const std::uint32_t mixedStart = static_cast<std::uint32_t>(target.mixedRoofScratch.size());
    const std::uint32_t gapStart = static_cast<std::uint32_t>(target.gapScratch.size());
    const std::uint32_t nearWallStart = static_cast<std::uint32_t>(target.wallScratch.size());
    const std::uint32_t farWallStart = static_cast<std::uint32_t>(target.farWallScratch.size());
    const std::uint32_t uniformCountStart = target.chunkCount;
    const std::uint32_t transitionCountStart = target.transitionChunkCount;
    const std::uint32_t mixedCountStart = target.mixedChunkCount;
    appendChunk(target, sampling);
    chunkSlicesOut->push_back(StaticSurfaceChunkSlice{
        .chunk = sampling.chunk,
        .uniformRoofOffset = uniformStart,
        .uniformRoofWordCount = static_cast<std::uint32_t>(target.drawWords.size()) - uniformStart,
        .transitionRoofOffset = transitionStart,
        .transitionRoofWordCount = static_cast<std::uint32_t>(target.transitionRoofScratch.size()) - transitionStart,
        .mixedRoofOffset = mixedStart,
        .mixedRoofWordCount = static_cast<std::uint32_t>(target.mixedRoofScratch.size()) - mixedStart,
        .gapOffset = gapStart,
        .gapWordCount = static_cast<std::uint32_t>(target.gapScratch.size()) - gapStart,
        .nearWallOffset = nearWallStart,
        .nearWallWordCount = static_cast<std::uint32_t>(target.wallScratch.size()) - nearWallStart,
        .farWallOffset = farWallStart,
        .farWallWordCount = static_cast<std::uint32_t>(target.farWallScratch.size()) - farWallStart,
        .uniformChunkCount = target.chunkCount - uniformCountStart,
        .transitionChunkCount = target.transitionChunkCount - transitionCountStart,
        .mixedChunkCount = target.mixedChunkCount - mixedCountStart,
    });
}

template <typename PlanChunk, typename AppendChunk>
void appendRegionalSurfaceBatches(RegionalSurfaceGeometry& geometry, std::span<const glm::vec4> chunks,
                                  const PlanChunk& planChunk, const AppendChunk& appendChunk,
                                  core::WorkQueue* workQueue, std::vector<RegionalSurfaceGeometry>& scratchBatches,
                                  std::vector<StaticSurfaceChunkSlice>* chunkSlicesOut = nullptr) {
    constexpr std::size_t minimumParallelDetailedChunks = 16U;
    constexpr std::size_t maximumParallelBatches = 32U;

    if (chunkSlicesOut != nullptr) {
        chunkSlicesOut->clear();
        chunkSlicesOut->reserve(chunks.size());
    }

    if (workQueue == nullptr || chunks.size() < minimumParallelDetailedChunks) {
        for (const auto chunk : chunks) {
            appendChunkRecordingSlice(geometry, planChunk(chunk), appendChunk, chunkSlicesOut);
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
            appendChunkRecordingSlice(geometry, sampling, appendChunk, chunkSlicesOut);
        }
        return;
    }

    // Partition into contiguous slices with balanced detailed chunk counts so WorkQueue work-stealing
    // distributes load cleanly across cores while ordered concatenation preserves exact determinism.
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
    std::vector<std::vector<StaticSurfaceChunkSlice>> batchSlices;
    if (chunkSlicesOut != nullptr) {
        batchSlices.resize(slices.size());
    }
    for (std::size_t sliceIndex = 0U; sliceIndex < slices.size(); ++sliceIndex) {
        clearRegionalSurfaceBatch(scratchBatches[sliceIndex]);
        if (chunkSlicesOut != nullptr) {
            batchSlices[sliceIndex].reserve(slices[sliceIndex].size());
        }
    }

    workQueue->runBatch(slices.size(), [&](std::size_t sliceIndex) {
        auto& target = scratchBatches[sliceIndex];
        auto* localSlices = chunkSlicesOut != nullptr ? &batchSlices[sliceIndex] : nullptr;
        for (const auto& sampling : slices[sliceIndex]) {
            appendChunkRecordingSlice(target, sampling, appendChunk, localSlices);
        }
    });

    for (std::size_t sliceIndex = 0U; sliceIndex < slices.size(); ++sliceIndex) {
        if (chunkSlicesOut != nullptr) {
            for (auto slice : batchSlices[sliceIndex]) {
                offsetChunkSlice(slice, geometry);
                chunkSlicesOut->push_back(slice);
            }
        }
        appendRegionalSurfaceBatch(geometry, scratchBatches[sliceIndex]);
    }
}

} // namespace derivean::render::world
