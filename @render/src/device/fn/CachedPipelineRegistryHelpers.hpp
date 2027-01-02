#pragma once

#include "pipeline-cache/fn/PipelineCacheHashing.hpp"
#include "pipeline-cache/schema/BinaryPipelineCacheEntryRecord.hpp"
#include "pipeline-cache/service/BinaryPipelineCache.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"
#include "string-identifier/constant/StringIdentifierConstants.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifierHash.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render::device::detail {

struct EmbeddedShaderDigestRecord {
    std::uint64_t contentHash64 = 0U;
    std::uint64_t byteCount = 0U;
};

struct ActiveGraphicsPipelineHashCapture {
    std::uint64_t vertexContentHash64 = 0U;
    std::uint64_t fragmentContentHash64 = 0U;
    std::uint64_t vertexLayoutHash64 = 0U;
    std::uint64_t fragmentLayoutHash64 = 0U;
    std::uint64_t totalShaderByteCount = 0U;
};

[[nodiscard]] inline ActiveGraphicsPipelineHashCapture*& currentThreadGraphicsHashCapture() noexcept {
    thread_local ActiveGraphicsPipelineHashCapture* activeCapture = nullptr;
    return activeCapture;
}

class ScopedGraphicsPipelineHashCapture final {
  public:
    explicit ScopedGraphicsPipelineHashCapture(ActiveGraphicsPipelineHashCapture& capture) noexcept
        : previousCapture_(currentThreadGraphicsHashCapture()) {
        currentThreadGraphicsHashCapture() = &capture;
    }

    ~ScopedGraphicsPipelineHashCapture() {
        currentThreadGraphicsHashCapture() = previousCapture_;
    }

    ScopedGraphicsPipelineHashCapture(const ScopedGraphicsPipelineHashCapture&) = delete;
    ScopedGraphicsPipelineHashCapture& operator=(const ScopedGraphicsPipelineHashCapture&) = delete;

  private:
    ActiveGraphicsPipelineHashCapture* previousCapture_ = nullptr;
};

[[nodiscard]] inline EmbeddedShaderDigestRecord resolveMemoizedEmbeddedShaderDigest(
    std::mutex& digestMutex,
    std::unordered_map<engine::stringIdentifier::StringIdentifier, EmbeddedShaderDigestRecord,
                       engine::stringIdentifier::StringIdentifierHash>& digestCache,
    engine::stringIdentifier::StringIdentifier resourceKey, terrain::EmbeddedResourceView resourceView) {
    {
        const std::scoped_lock lock(digestMutex);
        const auto existing = digestCache.find(resourceKey);
        if (existing != digestCache.end()) {
            return existing->second;
        }
    }
    const EmbeddedShaderDigestRecord computed{
        .contentHash64 = resourceView.isEmpty()
                             ? 0ULL
                             : pipelineCache::computeByteSpanFowlerNollVo1a64(
                                   std::span<const std::uint8_t>{resourceView.dataPointer, resourceView.byteCount}),
        .byteCount = static_cast<std::uint64_t>(resourceView.byteCount),
    };
    const std::scoped_lock lock(digestMutex);
    digestCache.emplace(resourceKey, computed);
    return computed;
}

struct CompiledPipelineTimingResult {
    std::uint64_t compileNanoseconds = 0U;
    std::uint64_t compileMicroseconds = 0U;
};

// Thread-safe single-flight pipeline acquisition: distinct keys compile concurrently across workers while
// identical keys never duplicate compilation.
template <typename PipelineType, typename BuilderCallback, typename RecordCallback, typename ReleaserCallback>
[[nodiscard]] inline PipelineType* acquireSingleFlightCachedPipeline(
    std::mutex& cacheMutex, std::condition_variable& cacheCondition,
    std::unordered_map<engine::stringIdentifier::StringIdentifier, PipelineType*,
                       engine::stringIdentifier::StringIdentifierHash>& cache,
    std::unordered_set<engine::stringIdentifier::StringIdentifier, engine::stringIdentifier::StringIdentifierHash>&
        inFlightKeys,
    pipelineCache::BinaryPipelineCache& binaryPipelineCache, engine::stringIdentifier::StringIdentifier cacheKey,
    BuilderCallback&& buildPipeline, RecordCallback&& recordEntry, ReleaserCallback&& releasePipeline) {
    {
        std::unique_lock lock(cacheMutex);
        for (;;) {
            const auto existing = cache.find(cacheKey);
            if (existing != cache.end()) {
                binaryPipelineCache.recordInMemoryPipelineHit();
                return existing->second;
            }
            if (!inFlightKeys.contains(cacheKey)) {
                inFlightKeys.insert(cacheKey);
                break;
            }
            cacheCondition.wait(lock, [&] {
                return !inFlightKeys.contains(cacheKey);
            });
        }
    }

    struct InFlightReleaseGuard {
        std::mutex& mutex;
        std::condition_variable& condition;
        std::unordered_set<engine::stringIdentifier::StringIdentifier, engine::stringIdentifier::StringIdentifierHash>&
            keys;
        engine::stringIdentifier::StringIdentifier key;
        bool active = true;

        void releaseNow() noexcept {
            if (!active) {
                return;
            }
            active = false;
            {
                const std::scoped_lock lock(mutex);
                keys.erase(key);
            }
            condition.notify_all();
        }

        ~InFlightReleaseGuard() {
            releaseNow();
        }
    } inFlightGuard{cacheMutex, cacheCondition, inFlightKeys, cacheKey};

    const auto compileStarted = std::chrono::steady_clock::now();
    PipelineType* compiledPipeline = buildPipeline();
    const auto compileFinished = std::chrono::steady_clock::now();
    if (compiledPipeline == nullptr) {
        return nullptr;
    }

    const auto elapsedNanoseconds = static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(compileFinished - compileStarted).count());
    const CompiledPipelineTimingResult timingResult{
        .compileNanoseconds = elapsedNanoseconds,
        .compileMicroseconds = (elapsedNanoseconds + 500ULL) / 1000ULL,
    };
    recordEntry(timingResult);

    PipelineType* resolvedPipeline = compiledPipeline;
    {
        const std::scoped_lock lock(cacheMutex);
        const auto [iterator, inserted] = cache.emplace(cacheKey, compiledPipeline);
        if (!inserted) {
            releasePipeline(compiledPipeline);
            resolvedPipeline = iterator->second;
        }
        inFlightKeys.erase(cacheKey);
        inFlightGuard.active = false;
    }
    cacheCondition.notify_all();
    return resolvedPipeline;
}

} // namespace derivean::render::device::detail
