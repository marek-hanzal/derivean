#pragma once

#include <cstdint>

namespace derivean::engine::planetRun {

// Selects whether a planetary run initializes from early Deep Time formation or directly into the deterministic
// archetype showcase Sandbox planet.
enum class PlanetInitializationMode : std::uint8_t {
    DeepTimeFormation = 0U,
    SandboxShowcase = 1U,
};

} // namespace derivean::engine::planetRun
