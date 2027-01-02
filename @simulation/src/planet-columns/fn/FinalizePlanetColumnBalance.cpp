// Cohesive deterministic chunk-reduction finalizer for planetary mass, internal, and mechanical balance (281 lines).
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::planetColumns::detail {

void accumulateChunkBalanceTotals(CompensatedBalanceAccumulator& accumulator,
                                  const ChunkBalanceTotals& chunk) noexcept {
    world::accumulate(accumulator.mantleMass, chunk.mantleMass);
    world::accumulate(accumulator.basaltMass, chunk.basaltMass);
    world::accumulate(accumulator.felsicMass, chunk.felsicMass);
    world::accumulate(accumulator.surfaceIronMass, chunk.surfaceIronMass);
    world::accumulate(accumulator.crustalPoreFluidMass, chunk.crustalPoreFluidMass);
    world::accumulate(accumulator.spatialEvaporiteMass, chunk.spatialEvaporiteMass);
    world::accumulate(accumulator.crustalPoreCarbonateSoluteMass, chunk.crustalPoreCarbonateSoluteMass);
    world::accumulate(accumulator.crustalPoreSilicaAndIronSoluteMass, chunk.crustalPoreSilicaAndIronSoluteMass);
    world::accumulate(accumulator.crustalPoreHaliteSoluteMass, chunk.crustalPoreHaliteSoluteMass);
    world::accumulate(accumulator.waterMass, chunk.waterMass);
    world::accumulate(accumulator.surfaceIceMass, chunk.surfaceIceMass);
    world::accumulate(accumulator.continentalIceMass, chunk.continentalIceMass);
    world::accumulate(accumulator.spatialCrustCarbonateMass, chunk.spatialCrustCarbonateMass);
    world::accumulate(accumulator.spatialVegetationCarbonMass, chunk.spatialVegetationCarbonMass);
    world::accumulate(accumulator.weightedSeaIceSolidAngle, chunk.weightedSeaIceSolidAngle);
    world::accumulate(accumulator.mantleEnergy, chunk.mantleEnergy);
    world::accumulate(accumulator.mantleEnergy, chunk.mantleEnergyCompensation);
    world::accumulate(accumulator.crustEnergy, chunk.crustEnergy);
    world::accumulate(accumulator.crustEnergy, chunk.crustEnergyCompensation);
    world::accumulate(accumulator.lithosphericGravitationalPotentialEnergy,
                      chunk.lithosphericGravitationalPotentialEnergy);
    world::accumulate(accumulator.lithosphericGravitationalPotentialEnergy,
                      chunk.lithosphericGravitationalPotentialEnergyCompensation);
    world::accumulate(accumulator.lithosphericKineticEnergy, chunk.lithosphericKineticEnergy);
    world::accumulate(accumulator.mantleKineticEnergy, chunk.mantleKineticEnergy);
    world::accumulate(accumulator.weightedSurfaceTemperature, chunk.weightedSurfaceTemperature);
    world::accumulate(accumulator.weightedMantleTemperature, chunk.weightedMantleTemperature);
    world::accumulate(accumulator.totalAbsoluteBasalHeatPowerWatts, chunk.totalAbsoluteBasalHeatPowerWatts);
    world::accumulate(accumulator.totalNetSurfaceHeatPowerWatts, chunk.totalNetSurfaceHeatPowerWatts);
    world::accumulate(accumulator.solidAngleSum, chunk.solidAngle);
    accumulator.maximumCrustAgeSeconds = std::max(accumulator.maximumCrustAgeSeconds, chunk.maximumCrustAgeSeconds);
    accumulator.minimumSurfaceTemperature =
        std::min(accumulator.minimumSurfaceTemperature, chunk.minimumSurfaceTemperature);
    accumulator.maximumSurfaceTemperature =
        std::max(accumulator.maximumSurfaceTemperature, chunk.maximumSurfaceTemperature);
    accumulator.minimumElevation = std::min(accumulator.minimumElevation, chunk.minimumElevation);
    accumulator.maximumElevation = std::max(accumulator.maximumElevation, chunk.maximumElevation);
}

ChunkBalanceTotals combineChunkBalanceTotals(const CompensatedBalanceAccumulator& accumulator,
                                             std::size_t firstFailedColumnValue) noexcept {
    return ChunkBalanceTotals{
        .mantleMass = world::combined(accumulator.mantleMass),
        .basaltMass = world::combined(accumulator.basaltMass),
        .felsicMass = world::combined(accumulator.felsicMass),
        .surfaceIronMass = world::combined(accumulator.surfaceIronMass),
        .crustalPoreFluidMass = world::combined(accumulator.crustalPoreFluidMass),
        .spatialEvaporiteMass = world::combined(accumulator.spatialEvaporiteMass),
        .crustalPoreCarbonateSoluteMass = world::combined(accumulator.crustalPoreCarbonateSoluteMass),
        .crustalPoreSilicaAndIronSoluteMass = world::combined(accumulator.crustalPoreSilicaAndIronSoluteMass),
        .crustalPoreHaliteSoluteMass = world::combined(accumulator.crustalPoreHaliteSoluteMass),
        .waterMass = world::combined(accumulator.waterMass),
        .surfaceIceMass = world::combined(accumulator.surfaceIceMass),
        .continentalIceMass = world::combined(accumulator.continentalIceMass),
        .spatialCrustCarbonateMass = world::combined(accumulator.spatialCrustCarbonateMass),
        .spatialVegetationCarbonMass = world::combined(accumulator.spatialVegetationCarbonMass),
        .weightedSeaIceSolidAngle = world::combined(accumulator.weightedSeaIceSolidAngle),
        .mantleEnergy = accumulator.mantleEnergy.sum,
        .mantleEnergyCompensation = accumulator.mantleEnergy.remainder,
        .crustEnergy = accumulator.crustEnergy.sum,
        .crustEnergyCompensation = accumulator.crustEnergy.remainder,
        .lithosphericGravitationalPotentialEnergy = accumulator.lithosphericGravitationalPotentialEnergy.sum,
        .lithosphericGravitationalPotentialEnergyCompensation =
            accumulator.lithosphericGravitationalPotentialEnergy.remainder,
        .lithosphericKineticEnergy = world::combined(accumulator.lithosphericKineticEnergy),
        .mantleKineticEnergy = world::combined(accumulator.mantleKineticEnergy),
        .weightedSurfaceTemperature = world::combined(accumulator.weightedSurfaceTemperature),
        .weightedMantleTemperature = world::combined(accumulator.weightedMantleTemperature),
        .totalAbsoluteBasalHeatPowerWatts = world::combined(accumulator.totalAbsoluteBasalHeatPowerWatts),
        .totalNetSurfaceHeatPowerWatts = world::combined(accumulator.totalNetSurfaceHeatPowerWatts),
        .maximumCrustAgeSeconds = accumulator.maximumCrustAgeSeconds,
        .solidAngle = world::combined(accumulator.solidAngleSum),
        .minimumSurfaceTemperature = accumulator.minimumSurfaceTemperature,
        .maximumSurfaceTemperature = accumulator.maximumSurfaceTemperature,
        .minimumElevation = accumulator.minimumElevation,
        .maximumElevation = accumulator.maximumElevation,
        .firstFailedColumn = firstFailedColumnValue,
    };
}

void populatePlanetColumnBalanceGlobalLedgers(const PlanetColumns& columns, PlanetColumnBalance& balance) noexcept {
    balance.coreMassKilograms = columns.core.massKilograms;
    balance.coreInternalEnergyJoules = columns.core.internalEnergyJoules;
    balance.coreInternalEnergyCompensationJoules = columns.core.internalEnergyCompensationJoules;
    balance.cumulativeRadiatedEnergyJoules = columns.cumulativeRadiatedEnergyJoules;
    balance.cumulativeRadiatedEnergyCompensationJoules = columns.cumulativeRadiatedEnergyCompensationJoules;
    balance.cumulativeSolarInputEnergyJoules = columns.cumulativeSolarInputEnergyJoules;
    balance.cumulativeSolarInputEnergyCompensationJoules = columns.cumulativeSolarInputEnergyCompensationJoules;
    balance.cumulativeRadiogenicHeatJoules = columns.cumulativeRadiogenicHeatJoules;
    balance.cumulativeRadiogenicHeatCompensationJoules = columns.cumulativeRadiogenicHeatCompensationJoules;
    balance.cumulativeMechanicalToInternalWorkJoules = columns.cumulativeMechanicalToInternalWorkJoules;
    balance.cumulativeMechanicalToInternalWorkCompensationJoules =
        columns.cumulativeMechanicalToInternalWorkCompensationJoules;
    balance.cumulativeViscousMechanicalDissipationJoules = columns.cumulativeViscousMechanicalDissipationJoules;
    balance.cumulativeViscousMechanicalDissipationCompensationJoules =
        columns.cumulativeViscousMechanicalDissipationCompensationJoules;
    balance.cumulativeBuoyancyMechanicalWorkJoules = columns.cumulativeBuoyancyMechanicalWorkJoules;
    balance.cumulativeBuoyancyMechanicalWorkCompensationJoules =
        columns.cumulativeBuoyancyMechanicalWorkCompensationJoules;
    balance.cumulativeSegregatedCoreIronMassKilograms = columns.cumulativeSegregatedCoreIronMassKilograms;
    balance.cumulativeSegregatedCoreIronMassCompensationKilograms =
        columns.cumulativeSegregatedCoreIronMassCompensationKilograms;
    balance.bolideLedger = columns.bolideLedger;
}

PlanetColumnBalance finalizePlanetColumnBalanceFromChunks(const PlanetColumns& columns,
                                                          const ChunkBalanceTotals* chunkTotals,
                                                          std::size_t chunkCount) noexcept {
    PlanetColumnBalance balance{};
    populatePlanetColumnBalanceGlobalLedgers(columns, balance);

    CompensatedBalanceAccumulator totals{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        accumulateChunkBalanceTotals(totals, chunkTotals[chunkIndex]);
    }

    balance.mantleMassKilograms = world::combined(totals.mantleMass);
    balance.basaltMassKilograms = world::combined(totals.basaltMass);
    balance.felsicMassKilograms = world::combined(totals.felsicMass);
    balance.surfaceIronMassKilograms = world::combined(totals.surfaceIronMass);
    balance.crustalPoreFluidMassKilograms = world::combined(totals.crustalPoreFluidMass);
    balance.spatialEvaporiteMassKilograms = world::combined(totals.spatialEvaporiteMass);
    balance.crustalPoreCarbonateSoluteMassKilograms = world::combined(totals.crustalPoreCarbonateSoluteMass);
    balance.crustalPoreSilicaAndIronSoluteMassKilograms = world::combined(totals.crustalPoreSilicaAndIronSoluteMass);
    balance.crustalPoreHaliteSoluteMassKilograms = world::combined(totals.crustalPoreHaliteSoluteMass);
    balance.waterMassKilograms = world::combined(totals.waterMass);
    balance.surfaceIceMassKilograms = world::combined(totals.surfaceIceMass);
    balance.continentalIceMassKilograms = world::combined(totals.continentalIceMass);
    const double totalSolidAngleForIce = world::combined(totals.solidAngleSum);
    balance.seaIceAreaFraction =
        totalSolidAngleForIce > 0.0
            ? std::clamp(world::combined(totals.weightedSeaIceSolidAngle) / totalSolidAngleForIce, 0.0, 1.0)
            : 0.0;

    const auto& atmosphere = columns.atmosphere;
    balance.atmosphereGasMassKilograms = atmosphere.totalAtmosphericGasMassKilograms();
    balance.atmosphericOxygenMassKilograms = atmosphere.atmosphericOxygenMassKilograms;
    balance.atmosphericSilicateVaporMassKilograms = atmosphere.atmosphericSilicateVaporMassKilograms;
    balance.mantleVolatileMassKilograms = atmosphere.mantleWaterMassKilograms +
                                          atmosphere.mantleCarbonDioxideMassKilograms +
                                          atmosphere.mantleNitrogenMassKilograms;
    balance.crustCarbonateMassKilograms = atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    balance.spatialCrustCarbonateMassKilograms = world::combined(totals.spatialCrustCarbonateMass);
    balance.spatialVegetationCarbonMassKilograms = world::combined(totals.spatialVegetationCarbonMass);
    balance.buriedOrganicCarbonMassKilograms = atmosphere.buriedOrganicCarbonMassKilograms;
    balance.crustalOxidizedOxygenMassKilograms = atmosphere.crustalOxidizedOxygenMassKilograms;
    balance.condensedSurfaceWaterMassKilograms = atmosphere.condensedSurfaceWaterMassKilograms;
    balance.dissolvedSurfaceSaltMassKilograms = atmosphere.dissolvedSurfaceSaltMassKilograms;
    balance.mantleSaltMassKilograms = atmosphere.mantleSaltMassKilograms;
    balance.dissolvedSurfaceCarbonateMassKilograms = atmosphere.dissolvedSurfaceCarbonateMassKilograms;
    balance.dissolvedSurfaceSilicaMassKilograms = atmosphere.dissolvedSurfaceSilicaMassKilograms;

    const double totalDissolvedCarbonateMass =
        balance.dissolvedSurfaceCarbonateMassKilograms + balance.crustalPoreCarbonateSoluteMassKilograms;
    const double dissolvedCarbonateCarbonDioxideMass =
        totalDissolvedCarbonateMass / atmosphereState::stoichiometricCarbonateMassPerCarbonDioxideMass;
    const double dissolvedCarbonateCationMass =
        std::max(0.0, totalDissolvedCarbonateMass - dissolvedCarbonateCarbonDioxideMass);
    balance.boundCarbonateCationMassKilograms =
        balance.spatialCrustCarbonateMassKilograms *
            atmosphereState::stoichiometricCarbonateCationMassPerCarbonDioxideMass +
        dissolvedCarbonateCationMass;

    balance.totalConservedWaterMassKilograms =
        balance.waterMassKilograms + balance.continentalIceMassKilograms + balance.crustalPoreFluidMassKilograms +
        atmosphere.mantleWaterMassKilograms + atmosphere.condensedSurfaceWaterMassKilograms +
        atmosphere.atmosphericWaterVaporMassKilograms;
    balance.totalConservedCarbonDioxideMassKilograms =
        atmosphere.mantleCarbonDioxideMassKilograms + atmosphere.crustCarbonateCarbonDioxideMassKilograms +
        atmosphere.atmosphericCarbonDioxideMassKilograms + dissolvedCarbonateCarbonDioxideMass;
    balance.totalConservedElementalCarbonMassKilograms =
        atmosphereState::carbonMassFractionOfCarbonDioxide * balance.totalConservedCarbonDioxideMassKilograms +
        atmosphere.buriedOrganicCarbonMassKilograms + balance.spatialVegetationCarbonMassKilograms;
    balance.totalConservedRedoxOxygenMassKilograms =
        atmosphereState::oxygenMassFractionOfCarbonDioxide * balance.totalConservedCarbonDioxideMassKilograms +
        atmosphere.atmosphericOxygenMassKilograms + atmosphere.crustalOxidizedOxygenMassKilograms;
    balance.totalConservedNitrogenMassKilograms =
        atmosphere.mantleNitrogenMassKilograms + atmosphere.atmosphericNitrogenMassKilograms;
    balance.totalConservedEvaporiteSaltMassKilograms =
        balance.mantleSaltMassKilograms + balance.dissolvedSurfaceSaltMassKilograms +
        balance.spatialEvaporiteMassKilograms + balance.crustalPoreHaliteSoluteMassKilograms;
    balance.cumulativeEscapedWaterMassKilograms = atmosphere.cumulativeEscapedWaterMassKilograms;
    balance.cumulativeEscapedCarbonDioxideMassKilograms = atmosphere.cumulativeEscapedCarbonDioxideMassKilograms;
    balance.cumulativeEscapedNitrogenMassKilograms = atmosphere.cumulativeEscapedNitrogenMassKilograms;
    balance.cumulativeEscapedOxygenMassKilograms = atmosphere.cumulativeEscapedOxygenMassKilograms;
    balance.cumulativeEscapedSilicateVaporMassKilograms = atmosphere.cumulativeEscapedSilicateVaporMassKilograms;
    balance.cumulativeBolideDeliveredWaterMassKilograms = atmosphere.cumulativeBolideDeliveredWaterMassKilograms;
    balance.cumulativeBolideDeliveredCarbonDioxideMassKilograms =
        atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    balance.cumulativeBolideDeliveredNitrogenMassKilograms = atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms;
    balance.volatileAndAtmosphereInternalEnergyJoules = atmosphere.volatileAndAtmosphereInternalEnergyJoules;
    balance.cumulativeEscapedAtmosphericEnergyJoules = atmosphere.cumulativeEscapedAtmosphericEnergyJoules;
    balance.surfaceAtmosphericPressurePascals = atmosphere.surfacePressurePascals;

    world::CompensatedSum totalMass{};
    world::accumulate(totalMass, balance.coreMassKilograms);
    world::accumulate(totalMass, balance.surfaceIronMassKilograms);
    world::accumulate(totalMass, balance.mantleMassKilograms);
    world::accumulate(totalMass, balance.basaltMassKilograms);
    world::accumulate(totalMass, balance.felsicMassKilograms);
    world::accumulate(totalMass, balance.boundCarbonateCationMassKilograms);
    world::accumulate(totalMass, balance.dissolvedSurfaceSilicaMassKilograms);
    world::accumulate(totalMass, balance.crustalPoreSilicaAndIronSoluteMassKilograms);
    world::accumulate(totalMass, balance.crustalPoreFluidMassKilograms);
    world::accumulate(totalMass, balance.waterMassKilograms);
    world::accumulate(totalMass, balance.continentalIceMassKilograms);
    world::accumulate(totalMass, balance.atmosphereGasMassKilograms);
    world::accumulate(totalMass, balance.mantleVolatileMassKilograms);
    world::accumulate(totalMass, balance.crustCarbonateMassKilograms);
    world::accumulate(totalMass, dissolvedCarbonateCarbonDioxideMass);
    world::accumulate(totalMass, balance.buriedOrganicCarbonMassKilograms);
    world::accumulate(totalMass, balance.spatialVegetationCarbonMassKilograms);
    world::accumulate(totalMass, balance.crustalOxidizedOxygenMassKilograms);
    world::accumulate(totalMass, balance.condensedSurfaceWaterMassKilograms);
    world::accumulate(totalMass, balance.totalConservedEvaporiteSaltMassKilograms);
    balance.totalMassKilograms = world::combined(totalMass);

    world::accumulate(totals.mantleEnergy, columns.mantleMechanicalDissipationRemainderJoules);
    balance.mantleInternalEnergyJoules = totals.mantleEnergy.sum;
    balance.mantleInternalEnergyCompensationJoules = totals.mantleEnergy.remainder;
    balance.crustInternalEnergyJoules = totals.crustEnergy.sum;
    balance.crustInternalEnergyCompensationJoules = totals.crustEnergy.remainder;

    world::CompensatedSum totalEnergy{};
    world::accumulate(totalEnergy, balance.coreInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.coreInternalEnergyCompensationJoules);
    world::accumulate(totalEnergy, balance.mantleInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.mantleInternalEnergyCompensationJoules);
    world::accumulate(totalEnergy, balance.crustInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.crustInternalEnergyCompensationJoules);
    world::accumulate(totalEnergy, balance.volatileAndAtmosphereInternalEnergyJoules);
    balance.totalInternalEnergyJoules = world::combined(totalEnergy);

    balance.lithosphericGravitationalPotentialEnergyJoules = totals.lithosphericGravitationalPotentialEnergy.sum;
    balance.lithosphericGravitationalPotentialEnergyCompensationJoules =
        totals.lithosphericGravitationalPotentialEnergy.remainder;
    balance.lithosphericKineticEnergyJoules = world::combined(totals.lithosphericKineticEnergy);
    balance.mantleKineticEnergyJoules = world::combined(totals.mantleKineticEnergy);

    world::CompensatedSum totalMechanicalEnergy{};
    world::accumulate(totalMechanicalEnergy, balance.lithosphericGravitationalPotentialEnergyJoules);
    world::accumulate(totalMechanicalEnergy, balance.lithosphericGravitationalPotentialEnergyCompensationJoules);
    world::accumulate(totalMechanicalEnergy, balance.lithosphericKineticEnergyJoules);
    world::accumulate(totalMechanicalEnergy, balance.mantleKineticEnergyJoules);
    balance.totalMechanicalEnergyJoules = world::combined(totalMechanicalEnergy);

    world::accumulate(totalEnergy, balance.lithosphericGravitationalPotentialEnergyJoules);
    world::accumulate(totalEnergy, balance.lithosphericGravitationalPotentialEnergyCompensationJoules);
    world::accumulate(totalEnergy, balance.lithosphericKineticEnergyJoules);
    world::accumulate(totalEnergy, balance.mantleKineticEnergyJoules);
    balance.totalEnergyJoules = world::combined(totalEnergy);

    const double totalSolidAngle = world::combined(totals.solidAngleSum);
    balance.totalAbsoluteBasalHeatPowerWatts = world::combined(totals.totalAbsoluteBasalHeatPowerWatts);
    balance.totalNetSurfaceHeatPowerWatts = world::combined(totals.totalNetSurfaceHeatPowerWatts);
    balance.maximumCrustAgeSeconds = totals.maximumCrustAgeSeconds;
    balance.minimumSurfaceTemperatureKelvin = totals.minimumSurfaceTemperature;
    balance.maximumSurfaceTemperatureKelvin = totals.maximumSurfaceTemperature;
    balance.meanSurfaceTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(totals.weightedSurfaceTemperature) / totalSolidAngle) : 0.0;
    balance.meanMantleTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(totals.weightedMantleTemperature) / totalSolidAngle) : 0.0;
    balance.minimumElevationMeters = totals.minimumElevation;
    balance.maximumElevationMeters = totals.maximumElevation;
    return balance;
}

} // namespace derivean::simulation::planetColumns::detail
