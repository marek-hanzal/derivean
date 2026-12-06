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
    double cumulativeRadiatedEnergyJoules = 0.0;
    double lastInstantaneousRadiatedPowerWatts = 0.0;
    double cumulativeAbsorbedSolarEnergyJoules = 0.0;
    double lastInstantaneousAbsorbedSolarPowerWatts = 0.0;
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
};

} // namespace derivean::simulation::planet
