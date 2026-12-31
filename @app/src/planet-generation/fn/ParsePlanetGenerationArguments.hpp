#pragma once

#include "planet-generation/schema/PlanetGenerationCommand.hpp"

#include <cstdio>
#include <expected>
#include <span>
#include <string>
#include <string_view>

namespace derivean::application::planetGeneration {

void printPlanetGenerationUsage(std::FILE* outputStream);

[[nodiscard]] std::expected<PlanetGenerationCommand, std::string> parsePlanetGenerationArguments(
    std::span<const std::string_view> arguments);

} // namespace derivean::application::planetGeneration
