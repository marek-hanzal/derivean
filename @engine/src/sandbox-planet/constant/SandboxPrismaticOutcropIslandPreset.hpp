#pragma once

#include "sandbox-planet/constant/SandboxColumnPresets.hpp"
#include "sandbox-planet/constant/SandboxNorthernIslandPresets.hpp"
#include "sandbox-planet/schema/SandboxIslandDescriptor.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

namespace derivean::engine::sandboxPlanet {

// 11. Solidified mafic extrusive cooling-column outcrop and steep megablock massif in the sunlit southern-eastern
// hemisphere (>= 12 deg deep ocean clearance from every neighbor and > 45 deg separation from other orogenic pins so
// it receives its own dedicated [A] archetype pin on the Sandbox globe).
inline constexpr SandboxIslandDescriptor prismaticCoolingOutcropShowcaseIsland{
    .targetArchetype = terrainArchetypes::ArchetypeIdentifier::OrogenicFoldBelt,
    .centerLatitudeRadians = degreesToRadians(-14.0),
    .centerLongitudeRadians = degreesToRadians(44.0),
    .halfWidthRadians = degreesToRadians(5.0),
    .halfHeightRadians = degreesToRadians(5.0),
    .cornerRoundingRadians = degreesToRadians(0.85),
    .coastalShelfWidthRadians = degreesToRadians(3.5),
    .interiorRampWidthRadians = degreesToRadians(3.0),
    .marginTemplate = {.elevationMeters = 1'520.0,
                       .waterDepthMeters = 0.0,
                       .basaltThicknessMeters = 28'000.0,
                       .felsicThicknessMeters = 8'000.0,
                       .cratonicKeelThicknessMeters = 36'000.0,
                       .lithosphereThicknessMeters = 135'000.0,
                       .mantleTemperatureKelvin = 1'620.0,
                       .crustTemperatureKelvin = 490.0,
                       .surfaceTemperatureKelvin = 284.0,
                       .surfaceHeatFluxWattsPerSquareMeter = 0.064,
                       .basalHeatFluxWattsPerSquareMeter = 0.044,
                       .crustAgeGigayears = 0.45,
                       .brittleDamage = 0.42,
                       .soilThicknessMeters = 0.08,
                       .vegetationCarbonKilogramsPerSquareMeter = 0.12,
                       .maficVolcanicEdificeThicknessMeters = 520.0,
                       .lithosphereFabric = 0.28,
                       .strainRatePerSecond = 2.6e-15},
    .peakTemplate = {.elevationMeters = 2'680.0,
                     .waterDepthMeters = 0.0,
                     .basaltThicknessMeters = 34'000.0,
                     .felsicThicknessMeters = 7'000.0,
                     .cratonicKeelThicknessMeters = 44'000.0,
                     .lithosphereThicknessMeters = 145'000.0,
                     .mantleTemperatureKelvin = 1'620.0,
                     .crustTemperatureKelvin = 496.0,
                     .surfaceTemperatureKelvin = 282.5,
                     .surfaceHeatFluxWattsPerSquareMeter = 0.068,
                     .basalHeatFluxWattsPerSquareMeter = 0.046,
                     .crustAgeGigayears = 0.35,
                     .brittleDamage = 0.58,
                     .soilThicknessMeters = 0.05,
                     .vegetationCarbonKilogramsPerSquareMeter = 0.08,
                     .maficVolcanicEdificeThicknessMeters = 840.0,
                     .lithosphereFabric = 0.28,
                     .strainRatePerSecond = 3.8e-15},
    .coastalShelfTemplate = volcanicBasaltShelfColumnTemplate,
};

} // namespace derivean::engine::sandboxPlanet
