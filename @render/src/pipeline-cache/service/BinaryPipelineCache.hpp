#pragma once

#include "pipeline-cache/schema/BinaryPipelineCacheEntryRecord.hpp"
#include "pipeline-cache/schema/BinaryPipelineCacheLoadStatus.hpp"
#include "pipeline-cache/schema/PipelineCacheEnvironmentFingerprint.hpp"
#include "pipeline-cache/schema/PipelineCacheTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <atomic>
#include <cstdint>
#include <filesystem>
#include <mutex>
#include <unordered_map>

namespace derivean::render::pipelineCache {

// Thread-safe RAII manager for the persistent on-disk binary pipeline cache and runtime pipeline compilation telemetry.
class BinaryPipelineCache final {
  public:
    BinaryPipelineCache() = default;
    ~BinaryPipelineCache() = default;

    BinaryPipelineCache(const BinaryPipelineCache&) = delete;
    BinaryPipelineCache& operator=(const BinaryPipelineCache&) = delete;

    void initialize(SDL_GPUDevice* gpuDevice, SDL_GPUShaderFormat embeddedShaderFormat,
                    const BinaryPipelineCacheConfiguration& configuration = {});
    bool flushToDisk();
    void shutdownAndFlush() noexcept;

    [[nodiscard]] bool recordCompiledPipeline(const BinaryPipelineCacheEntryRecord& record,
                                              std::uint64_t compileNanoseconds);
    void recordInMemoryPipelineHit() noexcept;
    void recordFirstSurfaceFrameCompilation(std::uint64_t compiledPipelineCount,
                                            double compileStutterMilliseconds) noexcept;

    [[nodiscard]] std::uint64_t lookupHistoricalDurationMicroseconds(CachedPipelineKind pipelineKind,
                                                                     std::uint64_t pipelineIdentifierHash64,
                                                                     std::uint32_t colorTargetFormat) const noexcept;

    [[nodiscard]] PipelineCompilationSnapshot compilationSnapshot() const noexcept;
    [[nodiscard]] PipelineCacheTelemetry snapshotTelemetry() const noexcept;
    [[nodiscard]] bool hasUnflushedMutations() const noexcept;

    [[nodiscard]] const PipelineCacheEnvironmentFingerprint& environmentFingerprint() const noexcept {
        return environmentFingerprint_;
    }

    [[nodiscard]] const std::filesystem::path& cacheFilePath() const noexcept {
        return cacheFilePath_;
    }

  private:
    struct PipelineSlotKey {
        std::uint64_t pipelineIdentifierHash64 = 0U;
        std::uint32_t pipelineKind = 0U;
        std::uint32_t colorTargetFormat = 0U;

        [[nodiscard]] bool operator==(const PipelineSlotKey&) const noexcept = default;
    };

    struct PipelineSlotKeyHash {
        [[nodiscard]] std::size_t operator()(const PipelineSlotKey& key) const noexcept;
    };

    PipelineCacheEnvironmentFingerprint environmentFingerprint_{};
    std::filesystem::path cacheFilePath_;
    bool diskPersistenceEnabled_ = true;
    bool initialized_ = false;

    mutable std::mutex flushMutex_;
    mutable std::mutex cacheMutex_;
    std::unordered_map<PipelineSlotKey, BinaryPipelineCacheEntryRecord, PipelineSlotKeyHash> loadedDiskEntries_;
    std::unordered_map<PipelineSlotKey, BinaryPipelineCacheEntryRecord, PipelineSlotKeyHash> activeEntries_;
    BinaryPipelineCacheLoadStatus diskLoadStatus_ = BinaryPipelineCacheLoadStatus::NotLoaded;
    bool corruptCacheRecovered_ = false;
    std::uint64_t mutationGeneration_ = 0U;
    std::uint64_t persistedGeneration_ = 0U;
    std::uint32_t loadedDiskEntryCount_ = 0U;
    std::uint32_t persistedDiskEntryCount_ = 0U;
    std::uint64_t binaryCacheHitCount_ = 0U;
    std::uint64_t binaryCacheMissCount_ = 0U;
    std::uint64_t firstSurfaceFrameCompiledPipelineCount_ = 0U;
    double firstSurfaceFrameCompileStutterMilliseconds_ = 0.0;
    bool firstSurfaceFrameMeasured_ = false;

    std::atomic<std::uint64_t> inMemoryPipelineHitCount_{0U};
    std::atomic<std::uint64_t> totalCompiledPipelineCount_{0U};
    std::atomic<std::uint64_t> totalCompilationNanoseconds_{0U};
};

} // namespace derivean::render::pipelineCache
