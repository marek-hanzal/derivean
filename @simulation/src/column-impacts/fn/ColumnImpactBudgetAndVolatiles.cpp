#include "column-impacts/fn/ApplyColumnImpactBasinInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/ColumnImpactExcavation.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"

#include <algorithm>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts::detail {

BolideAccretionPartition computeBolideAccretionPartition(
    const planetColumns::PlanetColumns& columns, const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const crustalImpacts::BolideImpactSurfaceResponse& response) noexcept {
    const ProjectileMaterialComposition projectileMaterial =
        resolveProjectileMaterialComposition(speciesCatalog, bolide.projectileSpeciesKey);
    const double accretedIronMass = response.accretedMassKilograms * projectileMaterial.ironMassFraction;
    const double rawSilicatePortionMass = response.accretedMassKilograms - accretedIronMass;
    // Carbonaceous/chondritic silicate bolides deliver conserved H2O, CO2, and N2 volatiles when atmosphere is active
    // (Alexander et al. 2012; Marty 2012); metallic iron bolides and airless vacuum controls carry 0% volatiles.
    const double accretedWaterMass =
        columns.parameters.enableAtmosphere
            ? (rawSilicatePortionMass * columnAtmosphere::chondriticBolideWaterMassFraction)
            : 0.0;
    const double accretedCarbonDioxideMass =
        columns.parameters.enableAtmosphere
            ? (rawSilicatePortionMass * columnAtmosphere::chondriticBolideCarbonDioxideMassFraction)
            : 0.0;
    const double accretedNitrogenMass =
        columns.parameters.enableAtmosphere
            ? (rawSilicatePortionMass * columnAtmosphere::chondriticBolideNitrogenMassFraction)
            : 0.0;
    const double accretedVolatileMass = accretedWaterMass + accretedCarbonDioxideMass + accretedNitrogenMass;
    const double accretedSilicateMass = std::max(0.0, rawSilicatePortionMass - accretedVolatileMass);
    const double solidAccretedMass = accretedIronMass + accretedSilicateMass;
    // Compute incoming volatile enthalpy on PlanetAtmosphereState's exact enthalpy datum (condensed H2O at 255 K via
    // computeCondensedWaterSpecificEnthalpyJoulesPerKilogram, CO2 & N2 gas heat capacities) so volatile accretion
    // never injects artificial negative-datum refrigeration into the planetary atmosphere.
    const double solidIncomingEnthalpyJoules = solidAccretedMass *
                                               projectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin *
                                               incomingBolideEquilibriumTemperatureKelvin;
    const double accretedWaterEnthalpyJoules =
        accretedWaterMass * columnAtmosphere::computeCondensedWaterSpecificEnthalpyJoulesPerKilogram(
                                incomingBolideEquilibriumTemperatureKelvin);
    const double accretedCarbonDioxideEnthalpyJoules =
        accretedCarbonDioxideMass * columnAtmosphere::carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
        incomingBolideEquilibriumTemperatureKelvin;
    const double accretedNitrogenEnthalpyJoules = accretedNitrogenMass *
                                                  columnAtmosphere::nitrogenGasSpecificHeatJoulesPerKilogramKelvin *
                                                  incomingBolideEquilibriumTemperatureKelvin;
    const double volatileIncomingEnthalpyJoules =
        accretedWaterEnthalpyJoules + accretedCarbonDioxideEnthalpyJoules + accretedNitrogenEnthalpyJoules;
    return BolideAccretionPartition{
        .accretedIronMassKilograms = accretedIronMass,
        .accretedSilicateMassKilograms = accretedSilicateMass,
        .accretedWaterMassKilograms = accretedWaterMass,
        .accretedCarbonDioxideMassKilograms = accretedCarbonDioxideMass,
        .accretedNitrogenMassKilograms = accretedNitrogenMass,
        .accretedVolatileMassKilograms = accretedVolatileMass,
        .solidAccretedMassKilograms = solidAccretedMass,
        .solidIncomingEnthalpyJoules = solidIncomingEnthalpyJoules,
        .volatileIncomingEnthalpyJoules = volatileIncomingEnthalpyJoules,
        .incomingEnthalpyJoules = solidIncomingEnthalpyJoules + volatileIncomingEnthalpyJoules,
        .solidProjectileMaterial =
            ProjectileMaterialComposition{
                .ironMassFraction =
                    solidAccretedMass > 0.0 ? std::clamp(accretedIronMass / solidAccretedMass, 0.0, 1.0) : 0.0,
                .silicateMassFraction =
                    solidAccretedMass > 0.0 ? std::clamp(accretedSilicateMass / solidAccretedMass, 0.0, 1.0) : 1.0,
                .specificHeatCapacityJoulesPerKilogramKelvin =
                    projectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin,
            },
    };
}

// Deducts atmospheric escape mechanical work proportionally across (shockThermal, seismic, ejectaWork) so every
// component stays strictly non-negative, their sum equals totalGroundThermalizedJoules to machine precision, and
// both the 6-term KE partition and internal-energy conservation ledger close identically without double-subtraction.
GroundThermalizedEnergyPartition computeGroundThermalizedEnergyPartition(
    const crustalImpacts::BolideImpactSurfaceResponse& response, double grossGroundThermalizableEnergyJoules,
    const columnAtmosphere::ImpactAtmosphericErosionResult& erosion) noexcept {
    const double totalGroundThermalizedJoules =
        std::max(0.0, grossGroundThermalizableEnergyJoules - erosion.mechanicalEscapeWorkJoules);
    if (!(totalGroundThermalizedJoules > 0.0) || !(grossGroundThermalizableEnergyJoules > 0.0)) {
        return {};
    }
    const double retentionFraction =
        std::clamp(totalGroundThermalizedJoules / grossGroundThermalizableEnergyJoules, 0.0, 1.0);
    const double netShockThermal =
        std::min(totalGroundThermalizedJoules, response.shockThermalEnergyJoules * retentionFraction);
    const double remainingAfterShock = std::max(0.0, totalGroundThermalizedJoules - netShockThermal);
    const double netSeismic = std::min(remainingAfterShock, response.seismicRadiatedEnergyJoules * retentionFraction);
    const double netEjectaWork = std::max(0.0, remainingAfterShock - netSeismic);
    return GroundThermalizedEnergyPartition{
        .totalGroundThermalizedJoules = totalGroundThermalizedJoules,
        .netShockThermalEnergyJoules = netShockThermal,
        .netSeismicRadiatedEnergyJoules = netSeismic,
        .netEjectaAndExcavationEnergyJoules = netEjectaWork,
    };
}

columnAtmosphere::ImpactAtmosphericErosionResult depositBolideVolatilesAndErodeAtmosphere(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideImpactSurfaceResponse& response, const BolideAccretionPartition& accretion,
    double escapeVelocityMetersPerSecond, double planetRadiusMeters, double grossGroundThermalizableEnergyJoules,
    double globalMeanSurfaceTemperatureKelvin, bool deferAtmosphereRadiativeRefresh,
    bool* atmosphereMutatedOut) noexcept {
    const double effectiveTemperature =
        std::clamp(globalMeanSurfaceTemperatureKelvin > 0.0 ? globalMeanSurfaceTemperatureKelvin
                                                            : columns.surfaceTemperatureKelvin[hostCell],
                   50.0, 6000.0);
    const double projectileRadiusMeters = 0.5 * std::max(response.projectileDiameterMeters, 0.0);
    // Erode pre-impact ambient atmosphere FIRST so the impact blowoff plume removes existing air rather than the
    // bolide's own newly delivered volatiles (Shuvalov 2009 / Schlichting et al. 2015), passing the true projectile
    // mass for exact Shuvalov density scaling and capping mechanical escape work against the total non-escaping
    // ground thermalizable budget (shock + seismic + ejecta fallback) so totalGroundThermalizedJoules >= 0.
    columnAtmosphere::ImpactAtmosphericErosionResult erosion{};
    if (!response.airburstOccurred && response.surfaceImpactSpeedMetersPerSecond > 0.0 &&
        grossGroundThermalizableEnergyJoules > 0.0) {
        const double availableAtmosphericEscapeKineticEnergyJoules =
            std::max(grossGroundThermalizableEnergyJoules, 0.0);
        erosion = columnAtmosphere::applyImpactAtmosphericErosion(
            columns, projectileRadiusMeters, response.surfaceImpactSpeedMetersPerSecond, escapeVelocityMetersPerSecond,
            availableAtmosphericEscapeKineticEnergyJoules, effectiveTemperature, deferAtmosphereRadiativeRefresh,
            bolide.projectileMassKilograms);
    }
    const bool volatilesDelivered =
        accretion.accretedVolatileMassKilograms > 0.0 || accretion.volatileIncomingEnthalpyJoules > 0.0;
    const bool atmosphericDragHeated = response.atmosphericHeatingEnergyJoules > 0.0;
    if (volatilesDelivered) {
        columns.atmosphere.atmosphericWaterVaporMassKilograms += accretion.accretedWaterMassKilograms;
        columns.atmosphere.atmosphericCarbonDioxideMassKilograms += accretion.accretedCarbonDioxideMassKilograms;
        columns.atmosphere.atmosphericNitrogenMassKilograms += accretion.accretedNitrogenMassKilograms;
        columns.atmosphere.cumulativeBolideDeliveredWaterMassKilograms += accretion.accretedWaterMassKilograms;
        columns.atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms +=
            accretion.accretedCarbonDioxideMassKilograms;
        columns.atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms += accretion.accretedNitrogenMassKilograms;
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules += accretion.volatileIncomingEnthalpyJoules;
    }
    if (atmosphericDragHeated) {
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules += response.atmosphericHeatingEnergyJoules;
    }
    const bool atmosphereChanged = erosion.erodedMassKilograms > 0.0 || volatilesDelivered || atmosphericDragHeated;
    if (columns.parameters.enableAtmosphere && atmosphereChanged) {
        if (atmosphereMutatedOut != nullptr) {
            *atmosphereMutatedOut = true;
        }
        if (volatilesDelivered) {
            const double surfaceGravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
            const double surfaceArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
            if (deferAtmosphereRadiativeRefresh) {
                columnAtmosphere::refreshHydrostaticAtmosphereState(columns.atmosphere, surfaceGravity, surfaceArea,
                                                                    effectiveTemperature);
            } else {
                const double spatialWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
                columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, surfaceGravity, surfaceArea,
                                                                effectiveTemperature, 0.09, spatialWaterMass);
            }
        }
    }
    return erosion;
}

void recordBolideLedgerSummary(const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                               const crustalImpacts::BolideImpactSurfaceResponse& response,
                               const BolideAccretionPartition& accretion,
                               const columnAtmosphere::ImpactAtmosphericErosionResult& erosion,
                               const GroundThermalizedEnergyPartition& groundPartition, double planetRadiusMeters,
                               ColumnImpactStepSummary& summaryInOut) noexcept {
    ++summaryInOut.incomingBolideCount;
    summaryInOut.incomingMassKilograms += bolide.projectileMassKilograms;
    summaryInOut.escapedMassKilograms += response.escapedMassKilograms;
    summaryInOut.atmosphericEscapeMassKilograms += erosion.erodedMassKilograms;
    summaryInOut.deliveredKineticEnergyJoules += response.deliveredKineticEnergyJoules;
    summaryInOut.atmosphericHeatingEnergyJoules += response.atmosphericHeatingEnergyJoules;
    summaryInOut.shockThermalEnergyJoules += groundPartition.netShockThermalEnergyJoules;
    const double shockThermalRetentionFraction =
        response.shockThermalEnergyJoules > 0.0
            ? std::clamp(groundPartition.netShockThermalEnergyJoules / response.shockThermalEnergyJoules, 0.0, 1.0)
            : 1.0;
    summaryInOut.impactMeltVolumeCubicMeters += response.impactMeltVolumeCubicMeters * shockThermalRetentionFraction;
    summaryInOut.seismicRadiatedEnergyJoules += groundPartition.netSeismicRadiatedEnergyJoules;
    summaryInOut.ejectaAndExcavationEnergyJoules += groundPartition.netEjectaAndExcavationEnergyJoules;
    summaryInOut.escapedEjectaKineticEnergyJoules += response.escapedEjectaKineticEnergyJoules;
    summaryInOut.atmosphericEscapeKineticEnergyJoules += erosion.mechanicalEscapeWorkJoules;
    summaryInOut.incomingEnthalpyJoules += accretion.incomingEnthalpyJoules;
    summaryInOut.accretedIronMassKilograms += accretion.accretedIronMassKilograms;
    summaryInOut.accretedSilicateMassKilograms += accretion.accretedSilicateMassKilograms;
    summaryInOut.accretedVolatileMassKilograms += accretion.accretedVolatileMassKilograms;
    accumulateBolideImpactMomentum(bolide, response.escapedMassKilograms, response.escapedEjectaKineticEnergyJoules,
                                   erosion.erodedMassKilograms, erosion.mechanicalEscapeWorkJoules,
                                   erosion.escapedLinearMomentumMagnitudeKilogramMetersPerSecond, planetRadiusMeters,
                                   summaryInOut);
}

void depositRefractoryIntoMoltenColumn(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                       const BolideAccretionPartition& accretion,
                                       ColumnImpactStepSummary& summaryInOut) noexcept {
    const double ironEnthalpyJoules =
        accretion.solidIncomingEnthalpyJoules * accretion.solidProjectileMaterial.ironMassFraction;
    const double silicateEnthalpyJoules = accretion.solidIncomingEnthalpyJoules - ironEnthalpyJoules;
    if (accretion.accretedIronMassKilograms > 0.0) {
        // Explicit accounting boundary: metallic iron rains into the core conserving mass and incoming thermal
        // enthalpy; gravitational segregation energy release Delta E_grav ~ m_Fe * g * (R_planet - R_core) (Rubie et
        // al. 2003) is intentionally omitted here because VerifyPlanetColumnStep closes internal energy strictly
        // against thermal + bolide kinetic ledgers without a gravitational-potential reservoir.
        columns.core.massKilograms += accretion.accretedIronMassKilograms;
        columns.core.internalEnergyJoules += ironEnthalpyJoules;
        const double coreHeatCapacity =
            columns.core.massKilograms * columns.core.specificHeatCapacityJoulesPerKilogramKelvin;
        columns.core.temperatureKelvin = columns.core.internalEnergyJoules / std::max(coreHeatCapacity, 1.0);
        summaryInOut.accretedCoreMassKilograms += accretion.accretedIronMassKilograms;
    }
    if (accretion.accretedSilicateMassKilograms > 0.0 || silicateEnthalpyJoules > 0.0) {
        const ProjectileMaterialComposition silicateOnly{
            .ironMassFraction = 0.0,
            .silicateMassFraction = 1.0,
            .specificHeatCapacityJoulesPerKilogramKelvin =
                accretion.solidProjectileMaterial.specificHeatCapacityJoulesPerKilogramKelvin,
        };
        depositAccretedProjectileMassOnCell(columns, hostCell, silicateOnly, accretion.accretedSilicateMassKilograms,
                                            silicateEnthalpyJoules);
    }
}

} // namespace derivean::simulation::columnImpacts::detail
