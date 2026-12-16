#pragma once

#include <cstdint>

namespace derivean::engine::surfaceBolides {

// Physically grounded solar-system meteorite classes mapped deterministically onto the existing iron/silicate EOS
// species to provide authentic lithologic albedo and emissivity contrast against local planetary crust.
enum class BolideMeteoriteClass : std::uint8_t {
    OrdinaryChondrite = 0U,
    CarbonaceousChondrite = 1U,
    AchondriteBreccia = 2U,
    IronNickel = 3U,
    StonyIronPallasite = 4U,
};

} // namespace derivean::engine::surfaceBolides
