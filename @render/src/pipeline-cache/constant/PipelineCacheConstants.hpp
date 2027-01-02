#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::render::pipelineCache {

inline constexpr std::array<char, 8U> binaryPipelineCacheFileMagic{'D', 'R', 'V', 'P', 'S', 'O', '0', '1'};
inline constexpr std::uint32_t binaryPipelineCacheSchemaVersion = 1U;
inline constexpr std::uint32_t binaryPipelineCacheHeaderByteCount = 48U;
inline constexpr std::uint64_t maximumBinaryPipelineCacheFileBytes = 16ULL * 1024ULL * 1024ULL;
inline constexpr std::uint32_t maximumBinaryPipelineCacheEntryCount = 4096U;
inline constexpr std::uint32_t maximumBinaryPipelineCacheMetadataStringBytes = 2048U;

inline constexpr std::string_view defaultBinaryPipelineCacheFileName = "binary-pipeline-cache.bin";
inline constexpr std::string_view defaultPipelineCacheSubdirectoryName = "pipeline-cache";
inline constexpr const char* pipelineCacheDirectoryEnvironmentVariable = "DERIVEAN_PIPELINE_CACHE_DIRECTORY";

inline constexpr std::size_t minimumPrewarmWorkerThreadCount = 2U;
inline constexpr std::size_t maximumPrewarmWorkerThreadCount = 4U;

} // namespace derivean::render::pipelineCache
