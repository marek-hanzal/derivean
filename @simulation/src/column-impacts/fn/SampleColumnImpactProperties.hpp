#pragma once

#include "column-impacts/schema/ProjectileMaterialComposition.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnImpacts {

// Resolves continuous projectile constituent mass fractions and specific heat directly from BolideSpeciesCatalog EOS
// (safe even on single-species catalogs where metallicIronSpeciesKey aliases silicateChondriticSpeciesKey).
[[nodiscard]] inline ProjectileMaterialComposition resolveProjectileMaterialComposition(
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog, std::uint8_t projectileSpeciesKey) noexcept {
    if (speciesCatalog.metallicIronSpeciesKey != 0U && projectileSpeciesKey == speciesCatalog.metallicIronSpeciesKey) {
        const double ironFraction = std::clamp(speciesCatalog.metallicSpeciesIronMassFraction, 0.0, 1.0);
        return ProjectileMaterialComposition{
            .ironMassFraction = ironFraction,
            .silicateMassFraction = 1.0 - ironFraction,
            .specificHeatCapacityJoulesPerKilogramKelvin =
                speciesCatalog.metallicIronSpecificHeatJoulesPerKilogramKelvin,
        };
    }
    const double ironFraction = std::clamp(speciesCatalog.silicateSpeciesIronMassFraction, 0.0, 1.0);
    return ProjectileMaterialComposition{
        .ironMassFraction = ironFraction,
        .silicateMassFraction = 1.0 - ironFraction,
        .specificHeatCapacityJoulesPerKilogramKelvin =
            speciesCatalog.silicateChondriticSpecificHeatJoulesPerKilogramKelvin,
    };
}

[[nodiscard]] inline double computeColumnSolidCrustCompetence(const planetColumns::PlanetColumns& columns,
                                                              std::uint32_t cellIndex) noexcept {
    // Minimum possible solidus across basalt (1320 K), felsic (1120 K), and iron (1811 K) is felsicSolidus;
    // at liquidFraction == 0.0, smoothMeltMobilityFactor(0.0) = 7.69e-13 < 0.25 -> competence is identically 1.0.
    if (columns.surfaceTemperatureKelvin[cellIndex] <= planetColumns::felsicSolidusTemperatureKelvin &&
        columns.surfaceLiquidFraction[cellIndex] == 0.0) {
        return 1.0;
    }
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
    const double fluidMobility = columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
    return crustalImpacts::computeSolidCrustCompetenceFactor(columns.surfaceTemperatureKelvin[cellIndex],
                                                             phase.solidusTemperatureKelvin,
                                                             phase.liquidusTemperatureKelvin, fluidMobility);
}

// Resolves hydrostatic surface air density [kg/m^3] and isothermal scale height [m] from authoritative PlanetColumns
// atmosphere state (exact 0.0 in vacuum when enableAtmosphere == false or surfacePressurePascals <= 0).
inline void resolveColumnAtmosphericEntryProfile(const planetColumns::PlanetColumns& columns,
                                                 double fallbackTemperatureKelvin,
                                                 double& surfaceAirDensityKilogramsPerCubicMeterOut,
                                                 double& scaleHeightMetersOut) noexcept {
    surfaceAirDensityKilogramsPerCubicMeterOut = 0.0;
    scaleHeightMetersOut = 8'400.0;
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return;
    }
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    double scaleHeight = columns.atmosphere.scaleHeightMeters;
    if (!(scaleHeight > 0.0) || !std::isfinite(scaleHeight)) {
        const double molarMass = std::max(columns.atmosphere.meanMolarMassKilogramsPerMole, 0.002);
        const double temperature = std::max(fallbackTemperatureKelvin, 50.0);
        scaleHeight = (material::universalGasConstantJoulesPerMoleKelvin * temperature) / (molarMass * gravity);
    }
    scaleHeight = std::max(scaleHeight, 100.0);
    scaleHeightMetersOut = scaleHeight;
    surfaceAirDensityKilogramsPerCubicMeterOut = columns.atmosphere.surfacePressurePascals / (gravity * scaleHeight);
}

// Single authoritative target sampler shared across Deep-Time planetary bombardment and Day-Time live forecasting.
[[nodiscard]] inline crustalImpacts::LocalImpactTargetProperties sampleColumnImpactTargetProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
    double escapeVelocityMetersPerSecond) noexcept {
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);

    crustalImpacts::LocalImpactTargetProperties target{};
    target.surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
    target.escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond;
    target.planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    target.targetDensityKilogramsPerCubicMeter = bulk.bulkDensityKilogramsPerCubicMeter;
    target.surfaceSkinTemperatureKelvin = columns.surfaceTemperatureKelvin[cellIndex];
    target.structuralSolidusTemperatureKelvin = phase.solidusTemperatureKelvin;
    target.structuralLiquidusTemperatureKelvin = phase.liquidusTemperatureKelvin;
    target.targetSpecificHeatJoulesPerKilogramKelvin = phase.specificHeatJoulesPerKilogramKelvin;
    target.targetLatentHeatJoulesPerKilogram = phase.latentHeatJoulesPerKilogram;
    target.surfaceFluidMobilityFactor =
        columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
    target.lithosphereThicknessMeters = columns.lithosphereThicknessMeters[cellIndex];
    target.localPlasticDamage =
        cellIndex < columns.brittleDamage.size() ? std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0) : 0.0;
    resolveColumnAtmosphericEntryProfile(columns, columns.surfaceTemperatureKelvin[cellIndex],
                                         target.surfaceAtmosphericDensityKilogramsPerCubicMeter,
                                         target.atmosphericScaleHeightMeters);
    return target;
}

[[nodiscard]] inline double readPriorDegradationOpticalDepth(const crustalImpacts::CellImpactHistoryTrack& track,
                                                             float degradationScalar) noexcept {
    if (track.knotCount > 0U && track.knotCount <= crustalImpacts::maximumCellImpactHistoryKnotCount) {
        return std::max(static_cast<double>(track.knots[track.knotCount - 1U].cumulativeDegradationOpticalDepth), 0.0);
    }
    const double clampedDegradation = std::clamp(static_cast<double>(degradationScalar), 0.0, 1.0 - 1.0e-9);
    return clampedDegradation > 0.0 ? -std::log(1.0 - clampedDegradation) : 0.0;
}

} // namespace derivean::simulation::columnImpacts
