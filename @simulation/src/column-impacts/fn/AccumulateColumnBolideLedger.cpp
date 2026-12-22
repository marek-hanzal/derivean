#include "column-impacts/fn/AccumulateColumnBolideLedger.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>

namespace derivean::simulation::columnImpacts::detail {

void accumulateBolideEventIntoBatch(const ColumnImpactStepSummary& eventSummary, ColumnImpactStepSummary& batchSummary,
                                    ColumnBolideBatchAccumulator& accumulator) noexcept {
    batchSummary.incomingBolideCount += eventSummary.incomingBolideCount;
    batchSummary.airburstBolideCount += eventSummary.airburstBolideCount;
    batchSummary.solidCrustImpactCount += eventSummary.solidCrustImpactCount;
    batchSummary.moltenTargetImpactCount += eventSummary.moltenTargetImpactCount;
    batchSummary.resolvedBasinCount += eventSummary.resolvedBasinCount;
    batchSummary.subResolutionCraterCount += eventSummary.subResolutionCraterCount;
    batchSummary.plateCrackingImpactCount += eventSummary.plateCrackingImpactCount;
    batchSummary.newlyFracturedEdgeCount += eventSummary.newlyFracturedEdgeCount;
    batchSummary.maximumCraterDiameterMeters =
        std::max(batchSummary.maximumCraterDiameterMeters, eventSummary.maximumCraterDiameterMeters);
    batchSummary.maximumCraterExcavationDepthMeters =
        std::max(batchSummary.maximumCraterExcavationDepthMeters, eventSummary.maximumCraterExcavationDepthMeters);
    world::accumulate(accumulator.incomingMass, eventSummary.incomingMassKilograms);
    world::accumulate(accumulator.accretedCoreMass, eventSummary.accretedCoreMassKilograms);
    world::accumulate(accumulator.accretedIronMass, eventSummary.accretedIronMassKilograms);
    world::accumulate(accumulator.accretedSilicateMass, eventSummary.accretedSilicateMassKilograms);
    world::accumulate(accumulator.accretedVolatileMass, eventSummary.accretedVolatileMassKilograms);
    world::accumulate(accumulator.escapedMass, eventSummary.escapedMassKilograms);
    world::accumulate(accumulator.atmosphericEscapeMass, eventSummary.atmosphericEscapeMassKilograms);
    world::accumulate(accumulator.deliveredKineticEnergy, eventSummary.deliveredKineticEnergyJoules);
    world::accumulate(accumulator.incomingEnthalpy, eventSummary.incomingEnthalpyJoules);
    world::accumulate(accumulator.atmosphericHeatingEnergy, eventSummary.atmosphericHeatingEnergyJoules);
    world::accumulate(accumulator.shockThermalEnergy, eventSummary.shockThermalEnergyJoules);
    world::accumulate(accumulator.impactMeltVolume, eventSummary.impactMeltVolumeCubicMeters);
    world::accumulate(accumulator.seismicEnergy, eventSummary.seismicRadiatedEnergyJoules);
    world::accumulate(accumulator.ejectaEnergy, eventSummary.ejectaAndExcavationEnergyJoules);
    world::accumulate(accumulator.escapedEnergy, eventSummary.escapedEjectaKineticEnergyJoules);
    world::accumulate(accumulator.atmosphericEscapeKineticEnergy, eventSummary.atmosphericEscapeKineticEnergyJoules);
    world::accumulate(accumulator.excavatedCrustMass, eventSummary.excavatedCrustMassKilograms);
    world::accumulate(accumulator.incomingLinearMomentumCoordinateX,
                      eventSummary.incomingLinearMomentumKilogramMetersPerSecond.coordinateX);
    world::accumulate(accumulator.incomingLinearMomentumCoordinateY,
                      eventSummary.incomingLinearMomentumKilogramMetersPerSecond.coordinateY);
    world::accumulate(accumulator.incomingLinearMomentumCoordinateZ,
                      eventSummary.incomingLinearMomentumKilogramMetersPerSecond.coordinateZ);
    world::accumulate(accumulator.deliveredLinearMomentumCoordinateX,
                      eventSummary.deliveredLinearMomentumKilogramMetersPerSecond.coordinateX);
    world::accumulate(accumulator.deliveredLinearMomentumCoordinateY,
                      eventSummary.deliveredLinearMomentumKilogramMetersPerSecond.coordinateY);
    world::accumulate(accumulator.deliveredLinearMomentumCoordinateZ,
                      eventSummary.deliveredLinearMomentumKilogramMetersPerSecond.coordinateZ);
    world::accumulate(accumulator.escapedLinearMomentumCoordinateX,
                      eventSummary.escapedLinearMomentumKilogramMetersPerSecond.coordinateX);
    world::accumulate(accumulator.escapedLinearMomentumCoordinateY,
                      eventSummary.escapedLinearMomentumKilogramMetersPerSecond.coordinateY);
    world::accumulate(accumulator.escapedLinearMomentumCoordinateZ,
                      eventSummary.escapedLinearMomentumKilogramMetersPerSecond.coordinateZ);
    world::accumulate(accumulator.escapedLinearMomentumBound,
                      eventSummary.escapedLinearMomentumBoundKilogramMetersPerSecond);
    world::accumulate(accumulator.incomingAngularMomentumCoordinateX,
                      eventSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond.coordinateX);
    world::accumulate(accumulator.incomingAngularMomentumCoordinateY,
                      eventSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond.coordinateY);
    world::accumulate(accumulator.incomingAngularMomentumCoordinateZ,
                      eventSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ);
    world::accumulate(accumulator.deliveredAngularMomentumCoordinateX,
                      eventSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond.coordinateX);
    world::accumulate(accumulator.deliveredAngularMomentumCoordinateY,
                      eventSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond.coordinateY);
    world::accumulate(accumulator.deliveredAngularMomentumCoordinateZ,
                      eventSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ);
    world::accumulate(accumulator.escapedAngularMomentumCoordinateX,
                      eventSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond.coordinateX);
    world::accumulate(accumulator.escapedAngularMomentumCoordinateY,
                      eventSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond.coordinateY);
    world::accumulate(accumulator.escapedAngularMomentumCoordinateZ,
                      eventSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ);
}

void finalizeBolideBatchSummary(const ColumnBolideBatchAccumulator& accumulator,
                                ColumnImpactStepSummary& batchSummary) noexcept {
    batchSummary.incomingMassKilograms = world::combined(accumulator.incomingMass);
    batchSummary.accretedCoreMassKilograms = world::combined(accumulator.accretedCoreMass);
    batchSummary.accretedIronMassKilograms = world::combined(accumulator.accretedIronMass);
    batchSummary.accretedSilicateMassKilograms = world::combined(accumulator.accretedSilicateMass);
    batchSummary.accretedVolatileMassKilograms = world::combined(accumulator.accretedVolatileMass);
    batchSummary.escapedMassKilograms = world::combined(accumulator.escapedMass);
    batchSummary.atmosphericEscapeMassKilograms = world::combined(accumulator.atmosphericEscapeMass);
    batchSummary.deliveredKineticEnergyJoules = world::combined(accumulator.deliveredKineticEnergy);
    batchSummary.incomingEnthalpyJoules = world::combined(accumulator.incomingEnthalpy);
    batchSummary.atmosphericHeatingEnergyJoules = world::combined(accumulator.atmosphericHeatingEnergy);
    batchSummary.shockThermalEnergyJoules = world::combined(accumulator.shockThermalEnergy);
    batchSummary.impactMeltVolumeCubicMeters = world::combined(accumulator.impactMeltVolume);
    batchSummary.seismicRadiatedEnergyJoules = world::combined(accumulator.seismicEnergy);
    batchSummary.ejectaAndExcavationEnergyJoules = world::combined(accumulator.ejectaEnergy);
    batchSummary.escapedEjectaKineticEnergyJoules = world::combined(accumulator.escapedEnergy);
    batchSummary.atmosphericEscapeKineticEnergyJoules = world::combined(accumulator.atmosphericEscapeKineticEnergy);
    batchSummary.excavatedCrustMassKilograms = world::combined(accumulator.excavatedCrustMass);
    batchSummary.incomingLinearMomentumKilogramMetersPerSecond = {
        world::combined(accumulator.incomingLinearMomentumCoordinateX),
        world::combined(accumulator.incomingLinearMomentumCoordinateY),
        world::combined(accumulator.incomingLinearMomentumCoordinateZ)};
    batchSummary.deliveredLinearMomentumKilogramMetersPerSecond = {
        world::combined(accumulator.deliveredLinearMomentumCoordinateX),
        world::combined(accumulator.deliveredLinearMomentumCoordinateY),
        world::combined(accumulator.deliveredLinearMomentumCoordinateZ)};
    batchSummary.escapedLinearMomentumKilogramMetersPerSecond = {
        world::combined(accumulator.escapedLinearMomentumCoordinateX),
        world::combined(accumulator.escapedLinearMomentumCoordinateY),
        world::combined(accumulator.escapedLinearMomentumCoordinateZ)};
    batchSummary.escapedLinearMomentumBoundKilogramMetersPerSecond =
        world::combined(accumulator.escapedLinearMomentumBound);
    batchSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond = {
        world::combined(accumulator.incomingAngularMomentumCoordinateX),
        world::combined(accumulator.incomingAngularMomentumCoordinateY),
        world::combined(accumulator.incomingAngularMomentumCoordinateZ)};
    batchSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond = {
        world::combined(accumulator.deliveredAngularMomentumCoordinateX),
        world::combined(accumulator.deliveredAngularMomentumCoordinateY),
        world::combined(accumulator.deliveredAngularMomentumCoordinateZ)};
    batchSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond = {
        world::combined(accumulator.escapedAngularMomentumCoordinateX),
        world::combined(accumulator.escapedAngularMomentumCoordinateY),
        world::combined(accumulator.escapedAngularMomentumCoordinateZ)};
}

void commitBolideBatchLedger(planetColumns::PlanetColumns& targetColumns,
                             const ColumnImpactStepSummary& summary) noexcept {
    auto& ledger = targetColumns.bolideLedger;
    planetColumns::accumulateCompensatedScalar(ledger.incomingMassKilograms, ledger.incomingMassCompensationKilograms,
                                               summary.incomingMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.coreAccretedMassKilograms,
                                               ledger.coreAccretedMassCompensationKilograms,
                                               summary.accretedCoreMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.ironAccretedMassKilograms,
                                               ledger.ironAccretedMassCompensationKilograms,
                                               summary.accretedIronMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.silicateAccretedMassKilograms,
                                               ledger.silicateAccretedMassCompensationKilograms,
                                               summary.accretedSilicateMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.volatileAccretedMassKilograms,
                                               ledger.volatileAccretedMassCompensationKilograms,
                                               summary.accretedVolatileMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.escapedMassKilograms, ledger.escapedMassCompensationKilograms,
                                               summary.escapedMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.atmosphericEscapeMassKilograms,
                                               ledger.atmosphericEscapeMassCompensationKilograms,
                                               summary.atmosphericEscapeMassKilograms);
    planetColumns::accumulateCompensatedScalar(ledger.incomingEnthalpyJoules, ledger.incomingEnthalpyCompensationJoules,
                                               summary.incomingEnthalpyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.atmosphericHeatingEnergyJoules,
                                               ledger.atmosphericHeatingEnergyCompensationJoules,
                                               summary.atmosphericHeatingEnergyJoules);
    planetColumns::accumulateCompensatedScalar(
        ledger.shockThermalEnergyJoules, ledger.shockThermalEnergyCompensationJoules, summary.shockThermalEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.seismicEnergyJoules, ledger.seismicEnergyCompensationJoules,
                                               summary.seismicRadiatedEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.ejectaWorkEnergyJoules, ledger.ejectaWorkEnergyCompensationJoules,
                                               summary.ejectaAndExcavationEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.escapedEnergyJoules, ledger.escapedEnergyCompensationJoules,
                                               summary.escapedEjectaKineticEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.atmosphericEscapeKineticEnergyJoules,
                                               ledger.atmosphericEscapeKineticEnergyCompensationJoules,
                                               summary.atmosphericEscapeKineticEnergyJoules);
    planetColumns::accumulateCompensatedScalar(ledger.deliveredKineticEnergyJoules,
                                               ledger.deliveredKineticEnergyCompensationJoules,
                                               summary.deliveredKineticEnergyJoules);
    ledger.incomingLinearMomentumKilogramMetersPerSecond = core::addVectors(
        ledger.incomingLinearMomentumKilogramMetersPerSecond, summary.incomingLinearMomentumKilogramMetersPerSecond);
    ledger.deliveredLinearMomentumKilogramMetersPerSecond = core::addVectors(
        ledger.deliveredLinearMomentumKilogramMetersPerSecond, summary.deliveredLinearMomentumKilogramMetersPerSecond);
    ledger.escapedLinearMomentumKilogramMetersPerSecond = core::addVectors(
        ledger.escapedLinearMomentumKilogramMetersPerSecond, summary.escapedLinearMomentumKilogramMetersPerSecond);
    planetColumns::accumulateCompensatedScalar(ledger.escapedLinearMomentumBoundKilogramMetersPerSecond,
                                               ledger.escapedLinearMomentumBoundCompensationKilogramMetersPerSecond,
                                               summary.escapedLinearMomentumBoundKilogramMetersPerSecond);
    ledger.incomingAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(ledger.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    ledger.deliveredAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(ledger.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    ledger.escapedAngularMomentumKilogramMetersSquaredPerSecond =
        core::addVectors(ledger.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                         summary.escapedAngularMomentumKilogramMetersSquaredPerSecond);

    auto& targetCatalog = targetColumns.impactCraters;
    targetCatalog.cumulativeBolideCount += summary.incomingBolideCount;
    targetCatalog.cumulativeImpactorAccretedMassKilograms += summary.accretedIronMassKilograms +
                                                             summary.accretedSilicateMassKilograms +
                                                             summary.accretedVolatileMassKilograms;
    targetCatalog.cumulativeImpactorDeliveredKineticEnergyJoules += summary.deliveredKineticEnergyJoules;
    targetCatalog.cumulativeImpactMeltVolumeCubicMeters += summary.impactMeltVolumeCubicMeters;
}

} // namespace derivean::simulation::columnImpacts::detail
