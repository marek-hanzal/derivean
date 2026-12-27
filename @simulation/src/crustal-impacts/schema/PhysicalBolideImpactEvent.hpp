#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Authoritative physical incoming bolide impact event generated purely in absolute physical time.
// Shared contract between Deep-Time crustal bombardment and Day-Time 3D voxel bolide delivery (Phase 4G-5).
struct PhysicalBolideImpactEvent {
    double impactTimeSeconds = 0.0;
    std::int64_t impactWholeSeconds = 0;
    double impactFractionalSeconds = 0.0;
    core::Vector3Double impactDirectionUnit{0.0, 1.0, 0.0};
    double projectileMassKilograms = 0.0;
    double projectileDensityKilogramsPerCubicMeter = 3300.0;
    std::uint8_t projectileSpeciesKey = 0U;
    double impactSpeedMetersPerSecond = 17'000.0;
    double impactAngleRadians = 0.7853981633974483;
    double impactAzimuthRadians = 0.0;
    double kineticEnergyJoules = 0.0;

    bool operator==(const PhysicalBolideImpactEvent&) const = default;
};

// EOS-derived projectile composition catalog (zero hardcoded species names; resolved dynamically from ComponentLaw).
struct BolideSpeciesCatalog {
    std::uint8_t silicateChondriticSpeciesKey = 0U;
    double silicateChondriticDensityKilogramsPerCubicMeter = 3300.0;
    double silicateChondriticSolidusTemperatureKelvin = 1400.0;
    double silicateChondriticSpecificHeatJoulesPerKilogramKelvin = 1200.0;
    double silicateChondriticLatentHeatJoulesPerKilogram = 4.5e5;
    double silicateSpeciesIronMassFraction = 0.0;

    std::uint8_t metallicIronSpeciesKey = 0U;
    double metallicIronDensityKilogramsPerCubicMeter = 7874.0;
    double metallicIronSolidusTemperatureKelvin = 1811.0;
    double metallicIronSpecificHeatJoulesPerKilogramKelvin = 650.0;
    double metallicIronLatentHeatJoulesPerKilogram = 2.47e5;
    double metallicSpeciesIronMassFraction = 1.0;

    bool operator==(const BolideSpeciesCatalog&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
