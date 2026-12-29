#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Live runtime toggles controlling individual archetype hierarchy layers, output channels, and per-archetype masks.
struct ArchetypeDebugSettings {
    bool enableWorldLayer = true;
    bool enableRegionalLayer = true;
    bool enableLocalLayer = true;
    bool enableMicroLayer = true;
    bool enableVolumeChannel = true;
    bool enableFluidChannel = true;
    bool enableInstanceChannel = true;
    bool forceFallbackMode = false;
    std::uint32_t enabledArchetypeBitmask = allArchetypesEnabledBitmask;

    bool operator==(const ArchetypeDebugSettings&) const = default;
};

[[nodiscard]] constexpr bool isArchetypeEnabledInDebugSettings(const ArchetypeDebugSettings& debugSettings,
                                                               ArchetypeIdentifier identifier) noexcept {
    return (debugSettings.enabledArchetypeBitmask & archetypeIdentifierBitmaskBit(identifier)) != 0U;
}

} // namespace derivean::engine::terrainArchetypes
