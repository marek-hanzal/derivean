#include "column-impacts/fn/SampleColumnImpactProperties.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "rheology/fn/MeltMobility.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnImpacts {

ProjectileMaterialComposition resolveProjectileMaterialComposition(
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

double computeColumnSolidCrustCompetence(const planetColumns::PlanetColumns& columns,
                                         std::uint32_t cellIndex) noexcept {
    const double surfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[cellIndex];
    const double liquidFraction = columns.surfaceLiquidFraction[cellIndex];
    const double lithosphereThicknessMeters = columns.lithosphereThicknessMeters[cellIndex];
    // Minimum possible solidus across basalt (1320 K), felsic (1120 K), and iron (1811 K) is felsicSolidus;
    // deep bulk lower-crustal partial melt insulated beneath a cool thick solid lid (T_surf <= 800 K && H_L >= 5 km)
    // remains load-bearing solid rock for surface bolides and cratering.
    if (surfaceTemperatureKelvin <= planetColumns::felsicSolidusTemperatureKelvin &&
        (liquidFraction == 0.0 ||
         !planetColumns::isCrustMeltSurfaceAccessible(surfaceTemperatureKelvin, lithosphereThicknessMeters))) {
        return 1.0;
    }
    const auto bulk = planetColumns::computeColumnCrustBulkProperties(columns, cellIndex);
    const auto phase = planetColumns::computeCrustPhaseProperties(bulk.felsicMassFraction, bulk.ironMassFraction);
    const double fluidMobility = rheology::smoothMeltMobilityFactor(liquidFraction);
    return crustalImpacts::computeSolidCrustCompetenceFactor(surfaceTemperatureKelvin, phase.solidusTemperatureKelvin,
                                                             phase.liquidusTemperatureKelvin, fluidMobility);
}

void resolveColumnAtmosphericEntryProfile(const planetColumns::PlanetColumns& columns, double fallbackTemperatureKelvin,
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

crustalImpacts::LocalImpactTargetProperties sampleColumnImpactTargetProperties(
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
    const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
        columns.surfaceTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex],
        columns.lithosphereThicknessMeters[cellIndex]);
    target.surfaceFluidMobilityFactor = rheology::smoothMeltMobilityFactor(surfaceAccessibleLiquidFraction);
    target.lithosphereThicknessMeters = columns.lithosphereThicknessMeters[cellIndex];
    target.localPlasticDamage =
        cellIndex < columns.brittleDamage.size() ? std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0) : 0.0;
    resolveColumnAtmosphericEntryProfile(columns, columns.surfaceTemperatureKelvin[cellIndex],
                                         target.surfaceAtmosphericDensityKilogramsPerCubicMeter,
                                         target.atmosphericScaleHeightMeters);
    return target;
}

double readPriorDegradationOpticalDepth(const crustalImpacts::CellImpactHistoryTrack& track,
                                        float degradationScalar) noexcept {
    if (track.knotCount > 0U && track.knotCount <= crustalImpacts::maximumCellImpactHistoryKnotCount) {
        return std::max(static_cast<double>(track.knots[track.knotCount - 1U].cumulativeDegradationOpticalDepth), 0.0);
    }
    const double clampedDegradation = std::clamp(static_cast<double>(degradationScalar), 0.0, 1.0 - 1.0e-9);
    return clampedDegradation > 0.0 ? -std::log(1.0 - clampedDegradation) : 0.0;
}

} // namespace derivean::simulation::columnImpacts
