#pragma once

#include "planet-persistence/schema/PlanetGenerationRequest.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>

namespace derivean::application::planetGeneration {

struct PlanetGenerationCommand {
    bool showHelp = false;
    std::optional<std::filesystem::path> inspectArchivePath{};
    std::optional<std::uint64_t> verifyCheckpointStep{};
    bool benchmarkLoad = true;
    engine::planetPersistence::PlanetGenerationRequest generationRequest{};
};

} // namespace derivean::application::planetGeneration
