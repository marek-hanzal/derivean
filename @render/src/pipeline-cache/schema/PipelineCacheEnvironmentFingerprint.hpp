#pragma once

#include <cstdint>
#include <string>

namespace derivean::render::pipelineCache {

struct PipelineCacheEnvironmentFingerprint {
    std::string backendName;
    std::string deviceName;
    std::string driverName;
    std::string driverVersion;
    std::string driverInformation;
    std::string platformName;
    std::uint32_t supportedShaderFormatsMask = 0U;
    std::uint32_t embeddedShaderFormat = 0U;
    std::uint64_t fingerprintHash64 = 0U;

    [[nodiscard]] bool operator==(const PipelineCacheEnvironmentFingerprint&) const noexcept = default;
};

} // namespace derivean::render::pipelineCache
