#pragma once

#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetAtmosphereConfiguration.hpp"
#include "planet/type/PlanetPhysicsToggles.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetConfiguration {
    std::uint64_t randomSeed = 42ULL;
    // Target physical spacing of the global SCVT Voronoi cells (~110 km => 40,962 cells on GPU).
    double targetCellSpacingKilometers = 110.0;
    std::uint32_t lloydRelaxationIterations = 16U;

    // Mean Earth reference parameters (Moritz 2000, GRS80).
    double planetRadiusMeters = 6371000.0;
    double surfaceGravityMetersPerSecondSquared = 9.80665;

    // Default initial planetary continuum material (Year-0 post-Theia molten ultramafic silicate mantle,
    // Solomatov 2000; Elkins-Tanton 2012). Switching to Water or Sand runs the exact same continuum solver.
    material::MaterialIdentifier primaryFluidMaterial =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);

    double referenceFluidDepthMeters = 2000.0;
    double initialMeanTemperatureKelvin = 2250.0;
    double initialWaveAmplitudeMeters = 45.0;
    double initialTemperatureAnomalyKelvin = 280.0;
    double minimumTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    double maximumTemperatureKelvin = 3200.0;

    // Slice 1: Stefan-Boltzmann radiative cooling to empty space (Stefan 1879; Boltzmann 1884; Fixsen 2009).
    bool enableRadiativeCoolingToSpace = true;
    double spaceBackgroundTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;

    // Slice 3: Stellar insolation (Faint Young Sun), continuous Earth-Moon tidal spin-down, axial obliquity, and Coriolis.
    astronomy::PlanetaryOrbitConfiguration astronomyConfiguration{};

    // Slice 4.1: Deep interior mantle reservoir, 4-isotope radiogenic decay (U/Th/K), and conductive/convective crust.
    interior::PlanetInteriorConfiguration interiorConfiguration{};

    // Epic #380 / #383: 2-layer dry planetary atmosphere parameters (enabled via physicsToggles.enablePlanetaryAtmosphere).
    PlanetAtmosphereConfiguration atmosphereConfiguration{};

    // Dimensionless quadratic basal turbulent drag coefficient for deep continuum flow.
    double turbulentBasalDragCoefficient = 0.0025;
    double maximumCourantNumber = 0.42;

    // Slice 4.3 (#95): Explicit A/B experiment process isolation flags (keeps ocean condensation off until Slice 6.2).
    PlanetPhysicsToggles physicsToggles{};
};

inline void applyPlanetPhysicsToggles(
    PlanetConfiguration& configuration,
    const PlanetPhysicsToggles& toggles
) noexcept {
    configuration.physicsToggles = toggles;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = toggles.enableCoolingAndConductiveCrust;
    configuration.interiorConfiguration.enableCrustalGrowth = toggles.enableCoolingAndConductiveCrust;
    configuration.interiorConfiguration.enableMantleConvectionAndPlumes =
        toggles.enableCoolingAndConductiveCrust && toggles.enableMantleConvectionAndPlumes;
    configuration.interiorConfiguration.enableDifferentiationAndIsostasy =
        toggles.enableCoolingAndConductiveCrust && toggles.enableDifferentiationAndIsostasy;
}

} // namespace derivean::simulation::planet
