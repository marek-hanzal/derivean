#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SurfaceChunkSampling.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <exception>
#include <span>
#include <system_error>
#include <thread>
#include <vector>

namespace derivean::render::world {

inline void clearRegionalSurfaceBatch(RegionalSurfaceGeometry& geometry) {
    geometry.drawWords.clear();
    geometry.transitionRoofScratch.clear();
    geometry.mixedRoofScratch.clear();
    geometry.gapScratch.clear();
    geometry.wallScratch.clear();
    geometry.chunkCount = geometry.transitionChunkCount = geometry.mixedChunkCount = 0U;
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
    geometry.chunkCount += batch.chunkCount;
    geometry.transitionChunkCount += batch.transitionChunkCount;
    geometry.mixedChunkCount += batch.mixedChunkCount;
}

template <typename PlanChunk, typename AppendChunk>
void appendRegionalSurfaceBatches(RegionalSurfaceGeometry& geometry, std::span<const glm::vec4> chunks,
                                  bool detailedTerrain, const PlanChunk& planChunk, const AppendChunk& appendChunk) {
    // Budget seven live pulses, player motion and the calling renderer before lending cores to this frame.
    constexpr unsigned reservedThreads = 9;
    constexpr unsigned maximumHelpers = 3;
    // 64 detailed chunks amortize a launch over at least 16,384 samples. Bound the scratch
    // per helper at 160 detailed chunks, beyond which larger groups did not improve frame time.
    constexpr std::size_t minimumDetailedChunks = 64;
    constexpr std::size_t maximumDetailedChunks = 160;
    const unsigned capacity =
        detailedTerrain && chunks.size() >= 2 * minimumDetailedChunks ? std::thread::hardware_concurrency() : 0U;
    const unsigned helpers = capacity > reservedThreads ? std::min(capacity - reservedThreads, maximumHelpers) : 0U;
    if (!helpers) {
        for (const auto chunk : chunks) {
            appendChunk(geometry, planChunk(chunk));
        }
        return;
    }

    // Only chunks without a uniform proof cost a full set of column queries. Keep contiguous runs so
    // concatenation preserves the original order, even where detailed chunks cluster around a fault.
    std::vector<SurfaceChunkSampling> plan;
    plan.reserve(chunks.size());
    std::size_t detailedCount = 0;
    for (const auto chunk : chunks) {
        const auto& sampling = plan.emplace_back(planChunk(chunk));
        detailedCount += !sampling.uniformColumn;
    }
    using Batch = std::span<const SurfaceChunkSampling>;
    const auto build = [&](RegionalSurfaceGeometry& target, Batch batch) {
        for (const auto& sampling : batch) {
            appendChunk(target, sampling);
        }
    };
    Batch remaining = plan;
    const auto take = [&](std::size_t length) {
        std::size_t end = 0;
        while (length != 0) {
            length -= !remaining[end++].uniformColumn;
        }
        const auto batch = remaining.first(end);
        remaining = remaining.subspan(end);
        return batch;
    };

    // Each worker owns a distinct result and exception slot until join (C++23 N4950,
    // [container.requirements.dataraces], [thread.jthread.cons], [thread.jthread.mem]).
    // Reuse only the capacities grown by this frame's geometry.
    std::array<RegionalSurfaceGeometry, maximumHelpers> results;
    while (detailedCount >= 2 * minimumDetailedChunks) {
        const auto count = std::min<std::size_t>(helpers + 1U, detailedCount / minimumDetailedChunks);
        const auto length = std::min(maximumDetailedChunks, detailedCount / count);
        const auto first = take(length);
        std::array<std::exception_ptr, maximumHelpers> errors{};
        std::array<std::jthread, maximumHelpers> workers;
        for (std::size_t index = 0; index + 1 < count; ++index) {
            const auto batch = take(length);
            clearRegionalSurfaceBatch(results[index]);
            try {
                workers[index] = std::jthread([&build, &results, &errors, batch, index] {
                    try {
                        build(results[index], batch);
                    } catch (...) {
                        errors[index] = std::current_exception();
                    }
                });
            } catch (const std::system_error&) {
                // A failed launch leaves this batch with the caller, in the same output slot.
                build(results[index], batch);
            }
        }
        build(geometry, first);
        for (std::size_t index = 0; index + 1 < count; ++index) {
            if (workers[index].joinable()) {
                workers[index].join();
            }
            if (errors[index]) {
                std::rethrow_exception(errors[index]);
            }
            appendRegionalSurfaceBatch(geometry, results[index]);
        }
        detailedCount -= length * count;
    }
    build(geometry, remaining);
}

} // namespace derivean::render::world
