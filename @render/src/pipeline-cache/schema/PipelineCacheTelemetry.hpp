#pragma once

#include "pipeline-cache/schema/BinaryPipelineCacheLoadStatus.hpp"

#include <cstdint>

namespace derivean::render::pipelineCache {

struct PipelineCompilationSnapshot {
    std::uint64_t totalCompiledPipelineCount = 0U;
    std::uint64_t totalCompilationNanoseconds = 0U;
    std::uint64_t inMemoryPipelineHitCount = 0U;
};

struct PipelineCacheTelemetry {
    std::uint32_t prewarmTotalPipelineCount = 0U;
    std::uint32_t prewarmCompletedPipelineCount = 0U;
    std::uint32_t prewarmFailedPipelineCount = 0U;
    double prewarmElapsedMilliseconds = 0.0;
    std::uint64_t inMemoryPipelineHitCount = 0U;
    std::uint64_t binaryCacheHitCount = 0U;
    std::uint64_t binaryCacheMissCount = 0U;
    std::uint64_t totalCompiledPipelineCount = 0U;
    double totalCompilationMilliseconds = 0.0;
    std::uint64_t firstSurfaceFrameCompiledPipelineCount = 0U;
    double firstSurfaceFrameCompileStutterMilliseconds = 0.0;
    bool firstSurfaceFrameMeasured = false;
    bool prewarmRunning = false;
    bool prewarmCompleted = false;
    bool prewarmCancelled = false;
    bool corruptCacheRecovered = false;
    BinaryPipelineCacheLoadStatus diskLoadStatus = BinaryPipelineCacheLoadStatus::NotLoaded;
    std::uint32_t loadedDiskEntryCount = 0U;
    std::uint32_t persistedDiskEntryCount = 0U;
};

} // namespace derivean::render::pipelineCache
