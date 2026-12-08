#pragma once

#include "math/type/Vector3Double.hpp"
#include "planet/type/ElevationHistogram.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetDiagnostics {
    time::SimulationClock elapsedSimulationClock{};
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
    // z_ref = PlanetConfiguration::referenceFluidDepthMeters over variable bathymetry with wetting/drying
    // (Lorenz 1955; Ringler et al. 2010; Fjordholm, Mishra & Tadmor 2011):
    //   h_ref,i = max(z_ref - b_i, 0),   u_b,i = max(b_i - z_ref, 0)
    //   E_mech  = sum_i [ 0.5 * rho * A_i * h_i * |u_i|^2
    //                   + rho * g * A_i * (u_b,i * h_i + 0.5 * (h_i - h_ref,i)^2) ]
    // Computed by the single shared contract computeCellMechanicalEnergy() across both CPU
    // initialization (computePlanetDiagnostics) and GPU readback (computeGpuPlanetDiagnostics).
    // Vanishes identically (0 J) for any resting shoreline equilibrium (h_i = max(z_ref - b_i, 0), u_i = 0).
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
    double minimumUpperMantleTemperatureKelvin = 0.0;
    double maximumUpperMantleTemperatureKelvin = 0.0;
    // Area- and heat-capacity-weighted across the active mantle layers.
    double meanWholeMantleTemperatureKelvin = 0.0;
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
    double maximumLithosphereThicknessMeters = 0.0;
    double minimumCrustBulkDensityKilogramsPerCubicMeter = 3300.0;
    double maximumCrustBulkDensityKilogramsPerCubicMeter = 3300.0;
    double maximumCrustFelsicFraction = 0.0;
    double meanCrustAgeSeconds = 0.0;
    double maximumCrustAgeSeconds = 0.0;
    // Signed maximum over active cells. Negative means heat flows into the mantle in every cell.
    double maximumBasalGeothermalFluxWattsPerSquareMeter = 0.0;
    double relativeCrustMantleMassDrift = 0.0;

    // Slice 4.4 (#97): Area-weighted hypsometric surface elevation histogram.
    ElevationHistogram elevationHistogram{};

    // Epic #380 / #383: 2-layer dry planetary atmosphere mass, thermal energy, temperature, and outgassing telemetry.
    double totalAtmosphereMassKilograms = 0.0;
    double relativeAtmosphereMassDrift = 0.0;
    double meanSurfaceAtmosphericPressurePascals = 0.0;
    double totalLowerAtmosphereThermalEnergyJoules = 0.0;
    double totalUpperAtmosphereThermalEnergyJoules = 0.0;
    double meanLowerAtmosphereTemperatureKelvin = 0.0;
    double meanUpperAtmosphereTemperatureKelvin = 0.0;
    double totalOutgassedAtmosphereMassKilograms = 0.0;
    double totalOutgassedAtmosphereEnergyJoules = 0.0;
    // Issue #384: 2-layer atmospheric kinetic & surface geopotential energy (Suarez & Takacs 1995;
    // Berrisford et al. 2011), peak layer winds, and acoustic/advective CFL telemetry.
    double totalAtmosphereKineticEnergyJoules = 0.0;
    double totalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalAtmosphereSurfaceGeopotentialWorkJoules = 0.0;
    double maximumLowerAtmosphereWindSpeedMetersPerSecond = 0.0;
    double maximumUpperAtmosphereWindSpeedMetersPerSecond = 0.0;
    double atmosphereCourantFriedrichsLewyNumber = 0.0;

    // Issue #385: 2-layer conservative SCVT atmospheric tracer mass, enthalpy, source, and optical-depth telemetry.
    double totalLowerAtmosphereSuspendedTracerMassKilograms = 0.0;
    double totalUpperAtmosphereSuspendedTracerMassKilograms = 0.0;
    double totalLowerAtmosphereDepositedTracerMassKilograms = 0.0;
    double totalUpperAtmosphereRemovedTracerMassKilograms = 0.0;
    double totalAtmosphereTracerSourceMassKilograms = 0.0;
    double relativeAtmosphereTracerMassDrift = 0.0;
    double totalAtmosphereTracerEnthalpyJoules = 0.0;
    double totalAtmosphereTracerSourceEnthalpyJoules = 0.0;
    double relativeAtmosphereTracerEnthalpyDrift = 0.0;
    double maximumAtmosphereTracerOpticalDepth = 0.0;
    bool hasActiveAirborneOrPendingAtmosphereTracer = false;
};

} // namespace derivean::simulation::planet
