#include "pipeline-cache/service/BinaryPipelineCache.hpp"

#include "pipeline-cache/constant/PipelineCacheConstants.hpp"
#include "pipeline-cache/fn/BinaryPipelineCacheSerialization.hpp"
#include "pipeline-cache/fn/PipelineCacheHashing.hpp"
#include "planet-persistence/fn/AtomicFileOperations.hpp"

#include <algorithm>
#include <cstdio>
#include <system_error>
#include <vector>

namespace derivean::render::pipelineCache {

std::size_t BinaryPipelineCache::PipelineSlotKeyHash::operator()(const PipelineSlotKey& key) const noexcept {
    std::uint64_t hashValue = combinePipelineCacheHashes(key.pipelineIdentifierHash64, key.pipelineKind);
    hashValue = combinePipelineCacheHashes(hashValue, key.colorTargetFormat);
    return static_cast<std::size_t>(hashValue);
}

void BinaryPipelineCache::initialize(SDL_GPUDevice* gpuDevice, SDL_GPUShaderFormat embeddedShaderFormat,
                                     const BinaryPipelineCacheConfiguration& configuration) {
    const std::scoped_lock lock(flushMutex_, cacheMutex_);
    loadedDiskEntries_.clear();
    activeEntries_.clear();
    corruptCacheRecovered_ = false;
    mutationGeneration_ = 0U;
    persistedGeneration_ = 0U;
    loadedDiskEntryCount_ = 0U;
    persistedDiskEntryCount_ = 0U;
    binaryCacheHitCount_ = 0U;
    binaryCacheMissCount_ = 0U;
    firstSurfaceFrameCompiledPipelineCount_ = 0U;
    firstSurfaceFrameCompileStutterMilliseconds_ = 0.0;
    firstSurfaceFrameMeasured_ = false;
    inMemoryPipelineHitCount_.store(0U, std::memory_order_relaxed);
    totalCompiledPipelineCount_.store(0U, std::memory_order_relaxed);
    totalCompilationNanoseconds_.store(0U, std::memory_order_relaxed);

    environmentFingerprint_ = queryGraphicsDeviceEnvironmentFingerprint(gpuDevice, embeddedShaderFormat);
    diskPersistenceEnabled_ = configuration.enableDiskPersistence;
    cacheFilePath_ = diskPersistenceEnabled_ ? resolvePipelineCacheFilePath(configuration.cacheDirectoryOverride)
                                             : std::filesystem::path{};
    initialized_ = true;

    if (!diskPersistenceEnabled_) {
        diskLoadStatus_ = BinaryPipelineCacheLoadStatus::Disabled;
        return;
    }

    std::error_code existsError;
    if (!std::filesystem::exists(cacheFilePath_, existsError) || existsError) {
        diskLoadStatus_ = BinaryPipelineCacheLoadStatus::MissingColdStart;
        return;
    }

    const auto fileBytes =
        engine::planetPersistence::readEntireFileBounded(cacheFilePath_, maximumBinaryPipelineCacheFileBytes);
    if (!fileBytes) {
        diskLoadStatus_ = BinaryPipelineCacheLoadStatus::CorruptRecovered;
        corruptCacheRecovered_ = true;
        ++mutationGeneration_;
        return;
    }

    const DeserializedBinaryPipelineCache decoded = deserializeBinaryPipelineCache(*fileBytes, environmentFingerprint_);
    diskLoadStatus_ = decoded.status;
    if (decoded.status != BinaryPipelineCacheLoadStatus::LoadedValid) {
        corruptCacheRecovered_ = (decoded.status == BinaryPipelineCacheLoadStatus::CorruptRecovered);
        ++mutationGeneration_;
        return;
    }

    for (const BinaryPipelineCacheEntryRecord& entry : decoded.entries) {
        const PipelineSlotKey slotKey{entry.pipelineIdentifierHash64, entry.pipelineKind, entry.colorTargetFormat};
        loadedDiskEntries_.emplace(slotKey, entry);
        activeEntries_.emplace(slotKey, entry);
    }
    loadedDiskEntryCount_ = static_cast<std::uint32_t>(loadedDiskEntries_.size());
    persistedDiskEntryCount_ = loadedDiskEntryCount_;
}

bool BinaryPipelineCache::flushToDisk() {
    const std::scoped_lock flushLock(flushMutex_);
    std::vector<BinaryPipelineCacheEntryRecord> sortedEntries;
    PipelineCacheEnvironmentFingerprint fingerprintCopy{};
    std::filesystem::path destinationPath;
    std::uint64_t flushedGeneration = 0U;
    {
        const std::scoped_lock lock(cacheMutex_);
        if (!initialized_ || !diskPersistenceEnabled_ || cacheFilePath_.empty()) {
            return false;
        }
        if (mutationGeneration_ == persistedGeneration_) {
            return true;
        }
        flushedGeneration = mutationGeneration_;
        sortedEntries.reserve(activeEntries_.size());
        for (const auto& [slotKey, entry] : activeEntries_) {
            static_cast<void>(slotKey);
            sortedEntries.push_back(entry);
        }
        fingerprintCopy = environmentFingerprint_;
        destinationPath = cacheFilePath_;
    }

    std::ranges::sort(sortedEntries, [](const BinaryPipelineCacheEntryRecord& left,
                                        const BinaryPipelineCacheEntryRecord& right) noexcept {
        if (left.pipelineKind != right.pipelineKind) {
            return left.pipelineKind < right.pipelineKind;
        }
        if (left.pipelineIdentifierHash64 != right.pipelineIdentifierHash64) {
            return left.pipelineIdentifierHash64 < right.pipelineIdentifierHash64;
        }
        return left.colorTargetFormat < right.colorTargetFormat;
    });

    std::error_code directoryError;
    if (destinationPath.has_parent_path()) {
        std::filesystem::create_directories(destinationPath.parent_path(), directoryError);
        if (directoryError) {
            std::fprintf(stderr, "[render] Failed to create pipeline cache directory: %s\n",
                         directoryError.message().c_str());
            return false;
        }
    }

    const std::vector<std::uint8_t> serializedBytes = serializeBinaryPipelineCache(fingerprintCopy, sortedEntries);
    const auto writeOutcome = engine::planetPersistence::writeFileAtomically(destinationPath, serializedBytes);
    if (!writeOutcome) {
        std::fprintf(stderr, "[render] Failed to persist binary pipeline cache: %s\n", writeOutcome.error().c_str());
        return false;
    }

    const std::scoped_lock lock(cacheMutex_);
    persistedGeneration_ = std::max(persistedGeneration_, flushedGeneration);
    persistedDiskEntryCount_ = static_cast<std::uint32_t>(sortedEntries.size());
    return true;
}

void BinaryPipelineCache::shutdownAndFlush() noexcept {
    try {
        static_cast<void>(flushToDisk());
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[render] Binary pipeline cache shutdown flush skipped: %s\n", failure.what());
    } catch (...) {
        std::fprintf(stderr, "[render] Binary pipeline cache shutdown flush encountered an unknown error.\n");
    }
    const std::scoped_lock lock(cacheMutex_);
    initialized_ = false;
}

bool BinaryPipelineCache::recordCompiledPipeline(const BinaryPipelineCacheEntryRecord& record,
                                                 std::uint64_t compileNanoseconds) {
    totalCompiledPipelineCount_.fetch_add(1U, std::memory_order_relaxed);
    totalCompilationNanoseconds_.fetch_add(compileNanoseconds, std::memory_order_relaxed);

    const PipelineSlotKey slotKey{record.pipelineIdentifierHash64, record.pipelineKind, record.colorTargetFormat};
    const std::scoped_lock lock(cacheMutex_);
    const auto loadedIterator = loadedDiskEntries_.find(slotKey);
    const bool matchesLoadedDiskEntry = loadedIterator != loadedDiskEntries_.end() &&
                                        loadedIterator->second.cacheKey64 == record.cacheKey64 &&
                                        loadedIterator->second.shaderContentHash64 == record.shaderContentHash64 &&
                                        loadedIterator->second.pipelineLayoutHash64 == record.pipelineLayoutHash64 &&
                                        loadedIterator->second.shaderBinaryByteCount == record.shaderBinaryByteCount;

    BinaryPipelineCacheEntryRecord updatedRecord = record;
    if (matchesLoadedDiskEntry) {
        ++binaryCacheHitCount_;
        updatedRecord.warmVerificationCount = loadedIterator->second.warmVerificationCount + 1U;
    } else {
        ++binaryCacheMissCount_;
        updatedRecord.warmVerificationCount = 1U;
        ++mutationGeneration_;
    }
    activeEntries_.insert_or_assign(slotKey, updatedRecord);
    return matchesLoadedDiskEntry;
}

void BinaryPipelineCache::recordInMemoryPipelineHit() noexcept {
    inMemoryPipelineHitCount_.fetch_add(1U, std::memory_order_relaxed);
}

void BinaryPipelineCache::recordFirstSurfaceFrameCompilation(std::uint64_t compiledPipelineCount,
                                                             double compileStutterMilliseconds) noexcept {
    const std::scoped_lock lock(cacheMutex_);
    if (!firstSurfaceFrameMeasured_) {
        firstSurfaceFrameCompiledPipelineCount_ = compiledPipelineCount;
        firstSurfaceFrameCompileStutterMilliseconds_ = compileStutterMilliseconds;
        firstSurfaceFrameMeasured_ = true;
    }
}

std::uint64_t BinaryPipelineCache::lookupHistoricalDurationMicroseconds(
    CachedPipelineKind pipelineKind, std::uint64_t pipelineIdentifierHash64,
    std::uint32_t colorTargetFormat) const noexcept {
    const PipelineSlotKey slotKey{pipelineIdentifierHash64, static_cast<std::uint32_t>(pipelineKind),
                                  colorTargetFormat};
    const std::scoped_lock lock(cacheMutex_);
    const auto iterator = activeEntries_.find(slotKey);
    return iterator != activeEntries_.end() ? iterator->second.compiledDurationMicroseconds : 0U;
}

PipelineCompilationSnapshot BinaryPipelineCache::compilationSnapshot() const noexcept {
    return PipelineCompilationSnapshot{
        .totalCompiledPipelineCount = totalCompiledPipelineCount_.load(std::memory_order_relaxed),
        .totalCompilationNanoseconds = totalCompilationNanoseconds_.load(std::memory_order_relaxed),
        .inMemoryPipelineHitCount = inMemoryPipelineHitCount_.load(std::memory_order_relaxed),
    };
}

PipelineCacheTelemetry BinaryPipelineCache::snapshotTelemetry() const noexcept {
    const PipelineCompilationSnapshot snapshot = compilationSnapshot();
    const std::scoped_lock lock(cacheMutex_);
    return PipelineCacheTelemetry{
        .inMemoryPipelineHitCount = snapshot.inMemoryPipelineHitCount,
        .binaryCacheHitCount = binaryCacheHitCount_,
        .binaryCacheMissCount = binaryCacheMissCount_,
        .totalCompiledPipelineCount = snapshot.totalCompiledPipelineCount,
        .totalCompilationMilliseconds = static_cast<double>(snapshot.totalCompilationNanoseconds) * 1.0e-6,
        .firstSurfaceFrameCompiledPipelineCount = firstSurfaceFrameCompiledPipelineCount_,
        .firstSurfaceFrameCompileStutterMilliseconds = firstSurfaceFrameCompileStutterMilliseconds_,
        .firstSurfaceFrameMeasured = firstSurfaceFrameMeasured_,
        .corruptCacheRecovered = corruptCacheRecovered_,
        .diskLoadStatus = diskLoadStatus_,
        .loadedDiskEntryCount = loadedDiskEntryCount_,
        .persistedDiskEntryCount = persistedDiskEntryCount_,
    };
}

bool BinaryPipelineCache::hasUnflushedMutations() const noexcept {
    const std::scoped_lock lock(cacheMutex_);
    return mutationGeneration_ != persistedGeneration_;
}

} // namespace derivean::render::pipelineCache
