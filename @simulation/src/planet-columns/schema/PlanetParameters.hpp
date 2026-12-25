#pragma once

#include "astronomy/solar/constant/ReferenceSolarConstant.hpp"

#include <cstdint>

namespace derivean::simulation::planetColumns {

// Authoritative planetary initialization parameters and global geometric invariants.
struct PlanetParameters {
    std::uint64_t seed = 42U;
    std::uint32_t subdivisionLevel = 5U;
    double totalMassKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double initialPotentialTemperatureKelvin = 2400.0;
    double mixingAmplitude = 0.05;
    double referenceRadiusMeters = 0.0;
    double surfaceGravityMetersPerSecondSquared = 0.0;
    double presentSolarConstantWattsPerSquareMeter = astronomy::referencePresentSolarConstantWattsPerSquareMeter;
    // Explicit analytical-test control flag: disables North (1975) latitude insolation variation so a uniform
    // sphere stays spherically symmetric without special-casing seed == 0 inside physical solvers.
    bool uniformInsolationControl = false;
    // External heliocentric bolide bombardment boundary condition (true = Earth-like Neukum-Ivanov-Hartmann 2001
    // flux shared with Day Time; false = isolated zero-flux control for spherical-symmetry analytical tests).
    bool enableBolideBombardment = true;
    // Coupled volatile & atmosphere evolution (true = terrestrial H2O/CO2/N2/silicate-vapor reservoirs, magma-ocean
    // partitioning, greenhouse transfer, weathering, and space escape; false = isolated vacuum analytical control).
    bool enableAtmosphere = true;
    // Coupled global biogeochemistry (true = oxygenic marine burial, volcanic/crustal reductant titration, emergent
    // Great Oxidation Event, oxidative kerogen weathering, and stratospheric ozone; false = abiotic control).
    bool enableBiosphere = true;
    // Multiplier on Earth-reference accessible volatile mass fractions (1.0 = Earth-like inventory, valid in [0, 10]).
    double volatileInventoryScale = 1.0;

    bool operator==(const PlanetParameters&) const = default;
};

} // namespace derivean::simulation::planetColumns
