#pragma once

#include "scene/schema/SandboxLightingPreset.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <string_view>

namespace derivean::sandbox {

// Human-facing observer descriptor for one deterministic showcase island in the Sandbox planet.
struct SandboxSceneDescriptor {
    std::string_view identifier;
    std::string_view displayName;
    std::string_view subtitle;
    std::string_view category;
    engine::terrainArchetypes::ArchetypeIdentifier archetype = engine::terrainArchetypes::ArchetypeIdentifier::Fallback;
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    bool defaultFlying = true;
    double defaultAltitudeMeters = 28.0;
    double defaultYawRadians = 0.45;
    double defaultPitchRadians = -0.18;
    SandboxLightingPreset defaultLightingPreset = SandboxLightingPreset::Morning;
};

} // namespace derivean::sandbox
