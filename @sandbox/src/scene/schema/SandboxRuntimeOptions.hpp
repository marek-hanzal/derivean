#pragma once

#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"

#include <cstdint>
#include <optional>
#include <string>

namespace derivean::sandbox {

struct SandboxRuntimeOptions {
    bool enableMcp = false;
    bool headless = false;
    bool hideUserInterface = false;
    std::uint32_t viewportWidthPixels = 1440U;
    std::uint32_t viewportHeightPixels = 900U;
    std::uint64_t seed = engine::sandboxPlanet::defaultSandboxPlanetSeed;
    unsigned surfaceRefinements = engine::sandboxPlanet::defaultSandboxSurfaceRefinements;
    std::optional<std::string> initialSceneIdentifier;
    std::optional<std::string> initialChecklistIdentifier;
};

} // namespace derivean::sandbox
