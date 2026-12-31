#pragma once

#include "planet-persistence/schema/PlanetGenerationRequest.hpp"

#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::engine::planetCli {

struct ParsedPlanetCliCommand {
    bool showHelp = false;
    std::optional<std::filesystem::path> inspectArchivePath{};
    std::optional<std::uint64_t> verifyCheckpointStep{};
    bool benchmarkLoad = true;
    planetPersistence::PlanetGenerationRequest generationRequest{};
};

void printPlanetCliUsage();

[[nodiscard]] std::expected<ParsedPlanetCliCommand, std::string> parsePlanetCliArguments(int argumentCount,
                                                                                         char** argumentValues);

} // namespace derivean::engine::planetCli
