#pragma once

#include "material/type/MaterialIdentifier.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::planet {

// Structure-of-Arrays authoritative global planetary continuum state on the SCVT Voronoi sphere.
// Supports any liquid or granular material over arbitrary bedrock topography b(x, y).
struct PlanetState {
    material::MaterialIdentifier primaryFluidMaterial =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    double elapsedTimeSeconds = 0.0;
    std::uint64_t completedStepCount = 0;

    double initialTotalFluidMassKilograms = 0.0;
    double initialTotalThermalEnergyJoules = 0.0;
    double initialTotalMantleEnergyJoules = 0.0;
    double cumulativeRadiatedEnergyJoules = 0.0;
    double lastInstantaneousRadiatedPowerWatts = 0.0;
    double cumulativeAbsorbedSolarEnergyJoules = 0.0;
    double lastInstantaneousAbsorbedSolarPowerWatts = 0.0;
    double cumulativeRadiogenicEnergyJoules = 0.0;
    double lastInstantaneousRadiogenicPowerWatts = 0.0;
    double lastInstantaneousGeothermalPowerWatts = 0.0;
    double lastCourantFriedrichsLewyNumber = 0.0;

    std::vector<double> fluidDepthMeters;
    std::vector<double> bedrockElevationMeters;
    std::vector<double> momentumComponentX;
    std::vector<double> momentumComponentY;
    std::vector<double> momentumComponentZ;
    std::vector<double> depthTemperatureProduct;
    std::vector<double> temperatureKelvin;
    std::vector<double> solidFraction;
    std::vector<material::MaterialIdentifier> cellMaterialIdentifiers;

    // Cached per-step tendencies and radiative fluxes for live diagnostics inspection.
    std::vector<double> depthRateMetersPerSecond;
    std::vector<double> temperatureRateKelvinPerSecond;
    std::vector<double> outgoingLongwaveFluxWattsPerSquareMeter;
    std::vector<double> cumulativeRadiatedDepthTemperature;
    std::vector<double> incomingShortwaveFluxWattsPerSquareMeter;
    std::vector<double> cumulativeAbsorbedSolarDepthTemperature;

    // Slice 4.1 + 4.2b: Per-cell 2-layer deep interior mantle reservoirs (upper asthenosphere delta T_u and
    // deep convecting lower mantle delta T_l, both referenced to initialMantlePotentialTemperatureKelvin for
    // exact 60 Hz & deep-time conservation), Stokes lateral-inhibition field delta T_broad, and crust/geothermal flux.
    std::vector<double> mantleTemperatureDeltaKelvin;
    std::vector<double> lowerMantleTemperatureDeltaKelvin;
    std::vector<double> broadUpperMantleDeltaKelvin;
    std::vector<double> crustThicknessMeters;
    std::vector<double> basalGeothermalFluxWattsPerSquareMeter;
    std::vector<double> cumulativeRadiogenicMantleDeltaKelvin;
    std::vector<double> cumulativeGeothermalDepthTemperature;

    // Slice 4.3 (#95): Explicit 3-layer separation (Chemical Crust / Mechanical Lithosphere / Asthenosphere)
    // with exact conserved column silicate mass (M_crust + M_mantle_source == const) and felsic component mass.
    std::vector<double> chemicalCrustThicknessMeters;
    std::vector<double> chemicalCrustMassKilogramsPerSquareMeter;
    std::vector<double> mantleSourceMassDeltaKilogramsPerSquareMeter;
    std::vector<double> mantleFelsicMassDeltaKilogramsPerSquareMeter;
    std::vector<double> crustFelsicFraction;
    std::vector<double> crustAgeSeconds;
    std::vector<double> lithosphereThicknessMeters;
    std::vector<double> crustBulkDensityKilogramsPerCubicMeter;
    std::vector<double> asthenosphereLog10ViscosityPascalSeconds;
    std::vector<double> dynamicTopographyMeters;
    std::vector<double> isostaticElevationMeters;

    // Scratch buffers reused across substeps to avoid per-step heap allocations.
    std::vector<double> scratchVelocityX;
    std::vector<double> scratchVelocityY;
    std::vector<double> scratchVelocityZ;
    std::vector<double> scratchWaveSpeedMetersPerSecond;
    std::vector<double> scratchHydrostaticPressure;
    std::vector<double> scratchDepthFluxAccumulator;
    std::vector<double> scratchEnthalpyFluxAccumulator;
    std::vector<double> scratchMomentumFluxX;
    std::vector<double> scratchMomentumFluxY;
    std::vector<double> scratchMomentumFluxZ;
    std::vector<double> scratchMantleFluxAccumulator;
    std::vector<double> scratchLowerMantleFluxAccumulator;
    std::vector<double> scratchBroadMantleFluxAccumulator;
};

} // namespace derivean::simulation::planet
