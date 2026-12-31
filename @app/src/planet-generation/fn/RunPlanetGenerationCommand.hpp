#pragma once

#include <span>
#include <string_view>

namespace derivean::application::planetGeneration {

// Executes headless CPU `.drvplanet` archive generation or inspection without initializing SDL or any GPU device.
[[nodiscard]] int runPlanetGenerationCommand(std::span<const std::string_view> arguments);

} // namespace derivean::application::planetGeneration
