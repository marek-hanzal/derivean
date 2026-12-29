#pragma once

#include "sandbox-planet/constant/SandboxColumnPresets.hpp"
#include "sandbox-planet/constant/SandboxNorthernIslandPresets.hpp"
#include "sandbox-planet/schema/SandboxIslandDescriptor.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

namespace derivean::engine::sandboxPlanet {

// 10. BolideImpactField: dry, heavily brittle-damaged mafic-anorthositic impact highland in the southern subtropical
// arid belt (centered on the prime meridian with >= 11 deg deep ocean clearance from every neighbor).
inline constexpr SandboxIslandDescriptor bolideImpactShowcaseIsland{
    .targetArchetype = terrainArchetypes::ArchetypeIdentifier::BolideImpactField,
    .centerLatitudeRadians = degreesToRadians(-28.0),
    .centerLongitudeRadians = degreesToRadians(0.0),
    .halfWidthRadians = degreesToRadians(5.0),
    .halfHeightRadians = degreesToRadians(5.0),
    .cornerRoundingRadians = degreesToRadians(0.85),
    .coastalShelfWidthRadians = degreesToRadians(3.5),
    .interiorRampWidthRadians = degreesToRadians(3.0),
    .marginTemplate = {.elevationMeters = 260.0,
                       .waterDepthMeters = 0.0,
                       .basaltThicknessMeters = 15'000.0,
                       .felsicThicknessMeters = 14'000.0,
                       .cratonicKeelThicknessMeters = 18'000.0,
                       .lithosphereThicknessMeters = 110'000.0,
                       .mantleTemperatureKelvin = 1'620.0,
                       .crustTemperatureKelvin = 470.0,
                       .surfaceTemperatureKelvin = 284.0,
                       .surfaceHeatFluxWattsPerSquareMeter = 0.050,
                       .basalHeatFluxWattsPerSquareMeter = 0.039,
                       .crustAgeGigayears = 3.8,
                       .sedimentLithificationFraction = 0.0,
                       .poreFluidMassPerSquareMeter = 0.0,
                       .brittleDamage = 0.64,
                       .soilThicknessMeters = 0.85,
                       .vegetationCarbonKilogramsPerSquareMeter = 0.0,
                       .lithosphereFabric = 0.12},
    .peakTemplate = {.elevationMeters = 460.0,
                     .waterDepthMeters = 0.0,
                     .basaltThicknessMeters = 15'500.0,
                     .felsicThicknessMeters = 14'500.0,
                     .cratonicKeelThicknessMeters = 20'000.0,
                     .lithosphereThicknessMeters = 116'000.0,
                     .mantleTemperatureKelvin = 1'620.0,
                     .crustTemperatureKelvin = 472.0,
                     .surfaceTemperatureKelvin = 285.5,
                     .surfaceHeatFluxWattsPerSquareMeter = 0.050,
                     .basalHeatFluxWattsPerSquareMeter = 0.039,
                     .crustAgeGigayears = 4.0,
                     .sedimentLithificationFraction = 0.0,
                     .poreFluidMassPerSquareMeter = 0.0,
                     .brittleDamage = 0.86,
                     .soilThicknessMeters = 1.45,
                     .vegetationCarbonKilogramsPerSquareMeter = 0.0,
                     .lithosphereFabric = 0.12},
    .coastalShelfTemplate = volcanicBasaltShelfColumnTemplate,
};

} // namespace derivean::engine::sandboxPlanet
