#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::planet {

// Structure-of-Arrays authoritative global planetary continuum state on the SCVT Voronoi sphere.
// Supports any liquid or granular material over arbitrary bedrock topography b(x, y).
struct PlanetState {
    material::MaterialIdentifier primaryFluidMaterial =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    time::SimulationClock elapsedSimulationClock{};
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
    // Authoritative global mean surface atmospheric pressure [Pa] (0 Pa when airless or atmosphere disabled).
    double surfaceAtmosphericPressurePascals = 0.0;
    double initialTotalAtmosphereMassKilograms = 0.0;
    double initialTotalLowerAtmosphereThermalEnergyJoules = 0.0;
    double initialTotalUpperAtmosphereThermalEnergyJoules = 0.0;
    double initialTotalAtmosphereKineticEnergyJoules = 0.0;
    double initialTotalAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double cumulativeOutgassedAtmosphereMassKilograms = 0.0;
    double cumulativeOutgassedAtmosphereEnergyJoules = 0.0;
    double cumulativeOutgassedAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double cumulativeAtmosphereSurfaceGeopotentialWorkJoules = 0.0;
    double initialTotalAtmosphereTracerMassKilograms = 0.0;
    double initialTotalAtmosphereTracerEnthalpyJoules = 0.0;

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
    // with exact conserved column silicate mass (M_crust + M_mantle_source == const), felsic component mass,
    // and authoritative two-pool upper-mantle melt depletion (resident + Rayleigh-Benard replenished) state.
    std::vector<double> chemicalCrustThicknessMeters;
    std::vector<double> chemicalCrustMassKilogramsPerSquareMeter;
    std::vector<double> mantleSourceMassDeltaKilogramsPerSquareMeter;
    std::vector<double> mantleFelsicMassDeltaKilogramsPerSquareMeter;
    // Negative sentinel (-1.0) on initialization means derive initial resident depletion from chemicalCrustMass on GPU upload.
    std::vector<double> upperMantleDepletedMeltMassKilogramsPerSquareMeter;
    std::vector<double> upperMantleReplenishedFertileFraction;
    std::vector<double> upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter;
    std::vector<double> crustFelsicFraction;
    std::vector<double> crustAgeSeconds;
    std::vector<double> lithosphereThicknessMeters;
    std::vector<double> crustBulkDensityKilogramsPerCubicMeter;
    std::vector<double> asthenosphereLog10ViscosityPascalSeconds;
    std::vector<double> dynamicTopographyMeters;
    std::vector<double> isostaticElevationMeters;

    // Epic #380 / #383: Authoritative per-cell 2-layer dry planetary atmosphere state on the SCVT sphere.
    std::vector<double> atmosphereLowerLayerMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereUpperLayerMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereLowerLayerMomentumComponentX;
    std::vector<double> atmosphereLowerLayerMomentumComponentY;
    std::vector<double> atmosphereLowerLayerMomentumComponentZ;
    std::vector<double> atmosphereUpperLayerMomentumComponentX;
    std::vector<double> atmosphereUpperLayerMomentumComponentY;
    std::vector<double> atmosphereUpperLayerMomentumComponentZ;
    std::vector<double> atmosphereLowerLayerEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereUpperLayerEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereLowerLayerTemperatureKelvin;
    std::vector<double> atmosphereUpperLayerTemperatureKelvin;
    std::vector<double> atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter;
    std::vector<double> atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter;
    std::vector<double> atmospherePendingOutgassingMassKilogramsPerSquareMeter;
    std::vector<double> atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter;
    std::vector<double> atmosphereSurfaceSensibleHeatFluxWattsPerSquareMeter;
    std::vector<double> atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereCumulativeSurfaceGeopotentialWorkJoulesPerSquareMeter;
    std::vector<double> atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter;

    // Epic #380 / #385: Authoritative per-cell 2-layer conservative SCVT atmospheric tracer carrier state
    // (1-to-1 lossless round-trip with GpuPlanetAtmosphereTracerCellState across snapshots and resets).
    std::vector<double> atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmospherePendingLowerLayerTracerSourceMassKilogramsPerSquareMeter;
    std::vector<double> atmospherePendingLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmospherePendingUpperLayerTracerSourceMassKilogramsPerSquareMeter;
    std::vector<double> atmospherePendingUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereCumulativeUpperLayerTracerSourceMassKilogramsPerSquareMeter;
    std::vector<double> atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter;
    std::vector<double> atmosphereCumulativeUpperLayerTracerSourceEnthalpyJoulesPerSquareMeter;
};

} // namespace derivean::simulation::planet
