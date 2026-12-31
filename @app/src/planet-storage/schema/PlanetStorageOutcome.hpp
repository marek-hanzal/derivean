#pragma once

#include <cstdint>
#include <filesystem>
#include <string>

namespace derivean::application {

struct PlanetStorageOutcome {
    std::filesystem::path archivePath{};
    std::filesystem::path sessionPath{};
    std::string planetIdentityHexadecimal{};
    std::uint64_t checkpointStep = 0U;
    std::uint64_t checkpointCount = 0U;
    std::uint64_t totalArchiveSizeBytes = 0U;
    double loadDurationMilliseconds = 0.0;
    bool archiveMutated = false;
};

} // namespace derivean::application
