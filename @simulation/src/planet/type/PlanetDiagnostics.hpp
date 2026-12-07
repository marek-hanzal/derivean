#pragma once

#include "math/type/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetDiagnostics {
    double elapsedTimeSeconds = 0.0;
    std::uint64_t completedStepCount = 0;

    double totalFluidMassKilograms = 0.0;
    double relativeMassDrift = 0.0;
    double totalThermalEnergyJoules = 0.0;
    double totalRadiatedEnergyJoules = 0.0;
    double instantaneousRadiatedPowerWatts = 0.0;
    double totalAbsorbedSolarEnergyJoules = 0.0;
    double instantaneousAbsorbedSolarPowerWatts = 0.0;
    double relativeThermalEnergyDrift = 0.0;
    double relativeEnergyBudgetDrift = 0.0;
    // Available mechanical energy [J] relative to the resting flat free-surface datum
    // z_ref = PlanetConfiguration::referenceFluidDepthMeters (Lorenz 1955; Ringler et al. 2010):
    //   E_mech = sum_i [ 0.5 * rho * A_i * h_i * |u_i|^2
    //                  + 0.5 * rho * g * A_i * ((b_i + h_i) - z_ref)^2 ]
    // Computed by the single shared contract computeCellMechanicalEnergy() across both CPU
    // initialization (computePlanetDiagnostics) and GPU readback (computeGpuPlanetDiagnostics).
    // Vanishes identically (0 J) for a flat resting fluid surface (b + h = z_ref, u = 0).
    double totalMechanicalEnergyJoules = 0.0;

    double minimumDepthMeters = 0.0;
    double meanDepthMeters = 0.0;
    double maximumDepthMeters = 0.0;

    double minimumTemperatureKelvin = 0.0;
    double meanTemperatureKelvin = 0.0;
    double maximumTemperatureKelvin = 0.0;
    double meanSolidFraction = 0.0;

    double maximumFlowSpeedMetersPerSecond = 0.0;
    double courantFriedrichsLewyNumber = 0.0;

    // Slice 3 astronomy telemetry (continuous Faint Young Sun, tidal spin-down, and axial obliquity).
    double solarConstantWattsPerSquareMeter = 0.0;
    double solarDaySeconds = 86400.0;
    double earthMoonDistanceMeters = 3.844e8;
    double solarDeclinationDegrees = 0.0;
    math::Vector3Double sunDirectionUnit{1.0, 0.0, 0.0};

    // Slice 4.1 deep interior thermal engine & crustal growth telemetry.
    double totalMantleThermalEnergyJoules = 0.0;
    double totalMantleEnergyDeltaJoules = 0.0;
    double totalRadiogenicEnergyJoules = 0.0;
    double instantaneousRadiogenicPowerWatts = 0.0;
    double instantaneousGeothermalPowerWatts = 0.0;
    double minimumMantleTemperatureKelvin = 0.0;
    double meanMantleTemperatureKelvin = 0.0;
    double maximumMantleTemperatureKelvin = 0.0;
    double minimumCrustThicknessMeters = 0.0;
    double meanCrustThicknessMeters = 0.0;
    double maximumCrustThicknessMeters = 0.0;
    double meanBasalGeothermalFluxWattsPerSquareMeter = 0.0;

    // Slice 4.3 (#95): 3-layer crustal differentiation & Airy isostatic topography telemetry.
    double minimumBedrockElevationMeters = 0.0;
    double maximumBedrockElevationMeters = 0.0;
    double meanChemicalCrustThicknessMeters = 0.0;
    double maximumChemicalCrustThicknessMeters = 0.0;
    double meanLithosphereThicknessMeters = 0.0;
    double maximumCrustFelsicFraction = 0.0;
    double meanCrustAgeSeconds = 0.0;
    double relativeCrustMantleMassDrift = 0.0;
};

} // namespace derivean::simulation::planet
