#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>

namespace derivean::render::pipelineCache {

enum class BinaryPipelineCacheLoadStatus : std::uint8_t {
    NotLoaded = 0U,
    LoadedValid = 1U,
    MissingColdStart = 2U,
    CorruptRecovered = 3U,
    EnvironmentMismatchRecovered = 4U,
    VersionMismatchRecovered = 5U,
    Disabled = 6U,
};

struct BinaryPipelineCacheConfiguration {
    std::optional<std::filesystem::path> cacheDirectoryOverride{};
    bool enableDiskPersistence = true;
};

} // namespace derivean::render::pipelineCache
