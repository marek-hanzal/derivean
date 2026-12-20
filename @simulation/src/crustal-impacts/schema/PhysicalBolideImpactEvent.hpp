#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <vector>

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

// Conservative stratigraphic overturning entry emitted whenever a resolved basin or evicted macro crater is baked
// permanently into the authoritative L_surface Voronoi shell.
struct BakedCraterCellTransfer {
    std::uint32_t cellIndex = 0U;
    double targetElevationDeltaMeters = 0.0;
    double excavationThicknessDemandMeters = 0.0;
    double ejectaDepositWeight = 0.0;
};

struct BakedCraterStratigraphyTransfer {
    std::vector<BakedCraterCellTransfer> cells;
};

// Conservative accreted projectile material deposited onto surfaceCap by one physical bolide (solid crust OR molten
// magma ocean).
struct BolideAccretionCellDeposit {
    std::uint32_t cellIndex = 0U;
    double thicknessMeters = 0.0;
};

struct BolideAccretionDeposit {
    std::uint8_t projectileSpeciesKey = 0U;
    double accretedMassKilograms = 0.0;
    double accretedVolumeCubicMeters = 0.0;
    std::vector<BolideAccretionCellDeposit> cells;
};

// Complete physical coupling feedback emitted by evolveCrustalImpacts for CrustalSurfaceState and 3D MaterialFields
// mass/energy coupling. Tracks 100% of incoming bolide mass (accreted + escaped) and kinetic energy partition
// (impact melt enthalpy + residual shock heat + seismic radiation + ejecta/excavation mechanical work + escape).
struct CrustalImpactSurfaceFeedback {
    std::vector<BakedCraterStratigraphyTransfer> bakedCraterTransfers;
    std::vector<BolideAccretionDeposit> bolideAccretionDeposits;
    // Flat per-cell double-precision total shock thermal energy [J] (impactMeltEnthalpy + residualShockHeat) for
    // O(cellCount) conservative 2D->3D MaterialFields energy closure (CEB-26).
    std::vector<double> cellShockThermalEnergyJoules;
    std::vector<float> cellPlasticDamageBoost;
    std::vector<float> cellImpactMeltThicknessMeters;
    std::vector<float> cellShockHeatFluxWattsPerSquareMeter;
    double stepDurationSeconds = 0.0;
    double deliveredImpactorMassKilograms = 0.0;
    double escapedImpactorMassKilograms = 0.0;
    double deliveredKineticEnergyJoules = 0.0;
    double deliveredShockThermalEnergyJoules = 0.0;
    double deliveredImpactMeltEnthalpyJoules = 0.0;
    double deliveredResidualShockHeatEnergyJoules = 0.0;
    double deliveredSeismicRadiatedEnergyJoules = 0.0;
    double deliveredEjectaAndExcavationEnergyJoules = 0.0;
    double escapedEjectaKineticEnergyJoules = 0.0;
    bool hasAnyStratigraphyOrReliefChange = false;
    bool hasAnyThermalOrMeltChange = false;
    bool hasAnyDamageChange = false;
};

} // namespace derivean::simulation::crustalImpacts
