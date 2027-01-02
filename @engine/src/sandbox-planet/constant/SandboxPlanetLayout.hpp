#pragma once

#include "sandbox-planet/constant/SandboxBolideIslandPreset.hpp"
#include "sandbox-planet/constant/SandboxColumnPresets.hpp"
#include "sandbox-planet/constant/SandboxNorthernIslandPresets.hpp"
#include "sandbox-planet/constant/SandboxPrismaticOutcropIslandPreset.hpp"
#include "sandbox-planet/constant/SandboxSouthernIslandPresets.hpp"
#include "sandbox-planet/schema/SandboxIslandDescriptor.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::sandboxPlanet {

inline constexpr std::uint64_t defaultSandboxPlanetSeed = 597U;
inline constexpr unsigned defaultSandboxSurfaceRefinements = 6U;
inline constexpr std::uint64_t defaultSandboxStepCount = 4'568U;
inline constexpr double defaultSandboxMantlePotentialTemperatureKelvin = 1'620.0;

// 9. Equatorial Multi-Zone Transition Island (18 deg x 10 deg): blends 5 terrestrial archetypes + coastal shelf.
inline constexpr SandboxIslandDescriptor equatorialTransitionShowcaseIsland{
    .targetArchetype = terrainArchetypes::ArchetypeIdentifier::StratifiedFluvialIncision,
    .centerLatitudeRadians = degreesToRadians(0.0),
    .centerLongitudeRadians = degreesToRadians(0.0),
    .halfWidthRadians = degreesToRadians(9.0),
    .halfHeightRadians = degreesToRadians(5.0),
    .cornerRoundingRadians = degreesToRadians(1.1),
    .coastalShelfWidthRadians = degreesToRadians(3.5),
    .interiorRampWidthRadians = degreesToRadians(2.4),
    .useTransitionStrip = true,
    .marginTemplate = sandboxTransitionStripTemplates[2U],
    .peakTemplate = sandboxTransitionStripTemplates[2U],
    .coastalShelfTemplate = biogenicCoralShelfColumnTemplate,
};

// Data-driven table of 10 standalone final-world archetype showcase islands/shoal/fjord + 1 equatorial Transition
// Island.
inline constexpr std::size_t sandboxIslandDescriptorCount = 11U;

inline constexpr std::array<SandboxIslandDescriptor, sandboxIslandDescriptorCount> sandboxIslandDescriptors{{
    orogenicFoldBeltShowcaseIsland,
    glacialCryosphereShowcaseIsland,
    subpolarGlacialFjordShowcaseIsland,
    stratifiedFluvialShowcaseIsland,
    jointedAreniteShowcaseIsland,
    carbonateCascadeShowcaseIsland,
    humusCanopyFloorShowcaseIsland,
    coralShoalShowcasePatch,
    equatorialTransitionShowcaseIsland,
    bolideImpactShowcaseIsland,
    prismaticCoolingOutcropShowcaseIsland,
}};

} // namespace derivean::engine::sandboxPlanet
