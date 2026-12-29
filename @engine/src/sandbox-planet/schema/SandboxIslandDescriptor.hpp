#pragma once

#include "sandbox-planet/schema/SandboxColumnTemplate.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

namespace derivean::engine::sandboxPlanet {

// Data-driven spatial showcase island descriptor over the neutral Sandbox ocean.
struct SandboxIslandDescriptor {
    terrainArchetypes::ArchetypeIdentifier targetArchetype = terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean;
    double centerLatitudeRadians = 0.0;
    double centerLongitudeRadians = 0.0;
    double halfWidthRadians = 0.0;
    double halfHeightRadians = 0.0;
    double cornerRoundingRadians = 0.0;
    double coastalShelfWidthRadians = 0.0;
    double interiorRampWidthRadians = 0.0;
    bool useTransitionStrip = false;
    SandboxColumnTemplate marginTemplate{};
    SandboxColumnTemplate peakTemplate{};
    SandboxColumnTemplate coastalShelfTemplate{};
};

} // namespace derivean::engine::sandboxPlanet
