#pragma once

#include <cstdint>

namespace derivean::render::pipelineCache {

enum class CachedPipelineKind : std::uint32_t {
    Unknown = 0U,
    RenderCompute = 1U,
    TerrainCompute = 2U,
    Graphics = 3U,
};

struct BinaryPipelineCacheEntryRecord {
    std::uint64_t cacheKey64 = 0U;
    std::uint64_t pipelineIdentifierHash64 = 0U;
    std::uint64_t shaderContentHash64 = 0U;
    std::uint64_t pipelineLayoutHash64 = 0U;
    std::uint64_t shaderBinaryByteCount = 0U;
    std::uint64_t compiledDurationMicroseconds = 0U;
    std::uint32_t pipelineKind = 0U;
    std::uint32_t colorTargetFormat = 0U;
    std::uint32_t warmVerificationCount = 0U;
    std::uint32_t entryFlags = 0U;
};

static_assert(sizeof(BinaryPipelineCacheEntryRecord) == 64U);

} // namespace derivean::render::pipelineCache
