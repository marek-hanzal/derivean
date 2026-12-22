// Cohesive incoming bolide stream application and initialization owner (441 lines): initializes ImpactCraterCatalog
// arrays on PlanetColumns and delivers exact dt-invariant bolides with Neumaier-compensated mass, enthalpy,
// thermalized-KE, and linear/angular momentum ledger closure, propagating catalog insertion failures atomically.
#include "column-impacts/fn/EvolveColumnImpacts.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-impacts/fn/ValidateColumnImpactCatalog.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <utility>

namespace derivean::simulation::columnImpacts {
namespace {

[[nodiscard]] const crustalImpacts::BolideSpeciesCatalog& sharedColumnBolideSpeciesCatalog() {
    static const auto catalog = crustalImpacts::resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    return catalog;
}

[[nodiscard]] double exactFractionalSeconds(const time::ExactSeconds& timestamp) noexcept {
    return timestamp.fractionalNumerator == 0U ? 0.0
                                               : (static_cast<double>(timestamp.fractionalNumerator) /
                                                  static_cast<double>(timestamp.fractionalDenominator));
}

} // namespace

void initializeColumnImpactCatalog(planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    auto& catalog = columns.impactCraters;
    catalog.bombardmentSeed = columns.parameters.seed;
    catalog.referenceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
    catalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0F);
    catalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    catalog.cellImpactBurialFluenceFloor.assign(cellCount, 0.0F);
    catalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
    catalog.cellImpactDegradation.assign(cellCount, 0.0F);
    catalog.cellImpactHistoryTracks.assign(cellCount, crustalImpacts::CellImpactHistoryTrack{});
    catalog.cellMesoscaleBandFluencePerSquareKilometer.assign(cellCount, {});
    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.assign(cellCount, 0.0F);
    catalog.cellMesoscaleBandHistoryTracks.assign(cellCount, {});
    catalog.cellBakedImpactReliefMeters.assign(cellCount, 0.0F);
    catalog.cellSurfaceGenerationId.resize(cellCount);
    catalog.cellMaterialOriginX.resize(cellCount);
    catalog.cellMaterialOriginY.resize(cellCount);
    catalog.cellMaterialOriginZ.resize(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double competence = computeColumnSolidCrustCompetence(columns, cellIndex);
        catalog.cellSurfaceGenerationId[cellIndex] = competence > 0.0 ? 0U : 1U;
        const auto& direction = grid.cellDirections[cellIndex];
        catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
        catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
        catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);
    }
}

std::vector<crustalImpacts::PhysicalBolideImpactEvent> generateColumnBolideEventsInInterval(
    const planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval) {
    if (!columns.parameters.enableBolideBombardment || !columns.grid || columns.columnCount() == 0U ||
        interval.durationSeconds <= time::ExactSeconds{0}) {
        return {};
    }
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared =
        std::clamp(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double escapeVelocityMetersPerSecond =
        std::sqrt(std::max(1.0, 2.0 * gravityMetersPerSecondSquared * planetRadiusMeters));
    const time::ExactSeconds intervalEnd = interval.beginSeconds + interval.durationSeconds;
    return crustalImpacts::generateBolideImpactStreamInExactWindow(
        columns.parameters.seed, interval.beginSeconds.wholeSeconds, exactFractionalSeconds(interval.beginSeconds),
        intervalEnd.wholeSeconds, exactFractionalSeconds(intervalEnd), planetRadiusMeters,
        escapeVelocityMetersPerSecond, sharedColumnBolideSpeciesCatalog());
}

std::vector<std::int64_t> listExactBolideArrivalWholeSeconds(const planetColumns::PlanetColumns& columns,
                                                             const time::PhysicalInterval& interval) {
    const auto events = generateColumnBolideEventsInInterval(columns, interval);
    std::vector<std::int64_t> arrivalWholeSeconds;
    arrivalWholeSeconds.reserve(events.size());
    for (const auto& event : events) {
        if (arrivalWholeSeconds.empty() || arrivalWholeSeconds.back() != event.impactWholeSeconds) {
            arrivalWholeSeconds.push_back(event.impactWholeSeconds);
        }
    }
    return arrivalWholeSeconds;
}

[[nodiscard]] std::expected<ColumnImpactStepSummary, std::string> applyColumnBolideEventsInternal(
    planetColumns::PlanetColumns& columns, std::span<const crustalImpacts::PhysicalBolideImpactEvent> events,
    NewlyCreatedMacroCraters* newlyCreatedOut, std::stop_token cancellation, core::WorkQueue* workQueue,
    bool enforceTransactionalCopy) {
    if (auto valid = validateCatalogStructureForEvolution(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column impacts evolution cancelled");
    }

    ColumnImpactStepSummary summary{};
    if (!columns.parameters.enableBolideBombardment || events.empty()) {
        columns.impactCraters.bombardmentSeed = columns.parameters.seed;
        columns.impactCraters.referenceGravityMetersPerSecondSquared =
            columns.parameters.surfaceGravityMetersPerSecondSquared;
        if (newlyCreatedOut != nullptr) {
            newlyCreatedOut->firstNewMacroCraterIndex = columns.impactCraters.macroCraters.size();
            newlyCreatedOut->arrivalTimesSeconds.clear();
        }
        return summary;
    }

    const std::uint32_t cellCount = columns.columnCount();
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double gravityMetersPerSecondSquared =
        std::clamp(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double escapeVelocityMetersPerSecond =
        std::sqrt(std::max(1.0, 2.0 * gravityMetersPerSecondSquared * planetRadiusMeters));
    const double characteristicCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const auto& speciesCatalog = sharedColumnBolideSpeciesCatalog();

    const bool needsTransactionalCandidate = enforceTransactionalCopy && !events.empty();
    planetColumns::PlanetColumns candidateStorage{};
    if (needsTransactionalCandidate) {
        candidateStorage = columns;
    }
    planetColumns::PlanetColumns& targetColumns = needsTransactionalCandidate ? candidateStorage : columns;
    auto& targetCatalog = targetColumns.impactCraters;
    targetCatalog.bombardmentSeed = targetColumns.parameters.seed;
    targetCatalog.referenceGravityMetersPerSecondSquared =
        targetColumns.parameters.surfaceGravityMetersPerSecondSquared;
    const std::size_t initialMacroCraterIndex = targetCatalog.macroCraters.size();
    std::vector<double> candidateArrivalTimes;
    std::vector<double>* arrivalTimesSink = nullptr;
    if (newlyCreatedOut != nullptr) {
        if (needsTransactionalCandidate) {
            arrivalTimesSink = &candidateArrivalTimes;
        } else {
            newlyCreatedOut->firstNewMacroCraterIndex = initialMacroCraterIndex;
            newlyCreatedOut->arrivalTimesSeconds.clear();
            arrivalTimesSink = &newlyCreatedOut->arrivalTimesSeconds;
        }
    }

    const double globalMeanSurfaceTemperature =
        targetColumns.parameters.enableAtmosphere
            ? planetColumns::computeSolidAngleWeightedMean(targetColumns.grid->cellSolidAnglesSteradians,
                                                           targetColumns.surfaceTemperatureKelvin, 288.0, workQueue)
            : -1.0;
    bool atmosphereMutatedInBatch = false;

    thread_local ColumnImpactApplicationWorkspace threadLocalWorkspace{};
    world::CompensatedSum incomingMassSum{};
    world::CompensatedSum accretedCoreMassSum{};
    world::CompensatedSum accretedIronMassSum{};
    world::CompensatedSum accretedSilicateMassSum{};
    world::CompensatedSum accretedVolatileMassSum{};
    world::CompensatedSum escapedMassSum{};
    world::CompensatedSum atmosphericEscapeMassSum{};
    world::CompensatedSum deliveredKineticEnergySum{};
    world::CompensatedSum incomingEnthalpySum{};
    world::CompensatedSum atmosphericHeatingEnergySum{};
    world::CompensatedSum shockThermalEnergySum{};
    world::CompensatedSum impactMeltVolumeSum{};
    world::CompensatedSum seismicEnergySum{};
    world::CompensatedSum ejectaEnergySum{};
    world::CompensatedSum escapedEnergySum{};
    world::CompensatedSum atmosphericEscapeKineticEnergySum{};
    world::CompensatedSum excavatedCrustMassSum{};
    world::CompensatedSum incomingLinearX{};
    world::CompensatedSum incomingLinearY{};
    world::CompensatedSum incomingLinearZ{};
    world::CompensatedSum deliveredLinearX{};
    world::CompensatedSum deliveredLinearY{};
    world::CompensatedSum deliveredLinearZ{};
    world::CompensatedSum escapedLinearX{};
    world::CompensatedSum escapedLinearY{};
    world::CompensatedSum escapedLinearZ{};
    world::CompensatedSum escapedLinearBoundSum{};
    world::CompensatedSum incomingAngularX{};
    world::CompensatedSum incomingAngularY{};
    world::CompensatedSum incomingAngularZ{};
    world::CompensatedSum deliveredAngularX{};
    world::CompensatedSum deliveredAngularY{};
    world::CompensatedSum deliveredAngularZ{};
    world::CompensatedSum escapedAngularX{};
    world::CompensatedSum escapedAngularY{};
    world::CompensatedSum escapedAngularZ{};

    for (const auto& event : events) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column impacts evolution cancelled");
        }
        ColumnImpactStepSummary eventSummary{};
        if (auto applied = applyBolideImpactToColumns(targetColumns, event, speciesCatalog,
                                                      escapeVelocityMetersPerSecond, characteristicCellSpacingMeters,
                                                      threadLocalWorkspace, eventSummary, arrivalTimesSink,
                                                      globalMeanSurfaceTemperature, true, &atmosphereMutatedInBatch);
            !applied) {
            return std::unexpected(std::move(applied.error()));
        }
        summary.incomingBolideCount += eventSummary.incomingBolideCount;
        summary.airburstBolideCount += eventSummary.airburstBolideCount;
        summary.solidCrustImpactCount += eventSummary.solidCrustImpactCount;
        summary.moltenTargetImpactCount += eventSummary.moltenTargetImpactCount;
        summary.resolvedBasinCount += eventSummary.resolvedBasinCount;
        summary.subResolutionCraterCount += eventSummary.subResolutionCraterCount;
        summary.plateCrackingImpactCount += eventSummary.plateCrackingImpactCount;
        summary.newlyFracturedEdgeCount += eventSummary.newlyFracturedEdgeCount;
        summary.maximumCraterDiameterMeters =
            std::max(summary.maximumCraterDiameterMeters, eventSummary.maximumCraterDiameterMeters);
        summary.maximumCraterExcavationDepthMeters =
            std::max(summary.maximumCraterExcavationDepthMeters, eventSummary.maximumCraterExcavationDepthMeters);
        world::accumulate(incomingMassSum, eventSummary.incomingMassKilograms);
        world::accumulate(accretedCoreMassSum, eventSummary.accretedCoreMassKilograms);
        world::accumulate(accretedIronMassSum, eventSummary.accretedIronMassKilograms);
        world::accumulate(accretedSilicateMassSum, eventSummary.accretedSilicateMassKilograms);
        world::accumulate(accretedVolatileMassSum, eventSummary.accretedVolatileMassKilograms);
        world::accumulate(escapedMassSum, eventSummary.escapedMassKilograms);
        world::accumulate(atmosphericEscapeMassSum, eventSummary.atmosphericEscapeMassKilograms);
        world::accumulate(deliveredKineticEnergySum, eventSummary.deliveredKineticEnergyJoules);
        world::accumulate(incomingEnthalpySum, eventSummary.incomingEnthalpyJoules);
        world::accumulate(atmosphericHeatingEnergySum, eventSummary.atmosphericHeatingEnergyJoules);
        world::accumulate(shockThermalEnergySum, eventSummary.shockThermalEnergyJoules);
        world::accumulate(impactMeltVolumeSum, eventSummary.impactMeltVolumeCubicMeters);
        world::accumulate(seismicEnergySum, eventSummary.seismicRadiatedEnergyJoules);
        world::accumulate(ejectaEnergySum, eventSummary.ejectaAndExcavationEnergyJoules);
        world::accumulate(escapedEnergySum, eventSummary.escapedEjectaKineticEnergyJoules);
        world::accumulate(atmosphericEscapeKineticEnergySum, eventSummary.atmosphericEscapeKineticEnergyJoules);
        world::accumulate(excavatedCrustMassSum, eventSummary.excavatedCrustMassKilograms);
        world::accumulate(incomingLinearX, eventSummary.incomingLinearMomentumKilogramMetersPerSecond.coordinateX);
        world::accumulate(incomingLinearY, eventSummary.incomingLinearMomentumKilogramMetersPerSecond.coordinateY);
        world::accumulate(incomingLinearZ, eventSummary.incomingLinearMomentumKilogramMetersPerSecond.coordinateZ);
        world::accumulate(deliveredLinearX, eventSummary.deliveredLinearMomentumKilogramMetersPerSecond.coordinateX);
        world::accumulate(deliveredLinearY, eventSummary.deliveredLinearMomentumKilogramMetersPerSecond.coordinateY);
        world::accumulate(deliveredLinearZ, eventSummary.deliveredLinearMomentumKilogramMetersPerSecond.coordinateZ);
        world::accumulate(escapedLinearX, eventSummary.escapedLinearMomentumKilogramMetersPerSecond.coordinateX);
        world::accumulate(escapedLinearY, eventSummary.escapedLinearMomentumKilogramMetersPerSecond.coordinateY);
        world::accumulate(escapedLinearZ, eventSummary.escapedLinearMomentumKilogramMetersPerSecond.coordinateZ);
        world::accumulate(escapedLinearBoundSum, eventSummary.escapedLinearMomentumBoundKilogramMetersPerSecond);
        world::accumulate(incomingAngularX,
                          eventSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond.coordinateX);
        world::accumulate(incomingAngularY,
                          eventSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond.coordinateY);
        world::accumulate(incomingAngularZ,
                          eventSummary.incomingAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ);
        world::accumulate(deliveredAngularX,
                          eventSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond.coordinateX);
        world::accumulate(deliveredAngularY,
                          eventSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond.coordinateY);
        world::accumulate(deliveredAngularZ,
                          eventSummary.deliveredAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ);
        world::accumulate(escapedAngularX,
                          eventSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond.coordinateX);
        world::accumulate(escapedAngularY,
                          eventSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond.coordinateY);
        world::accumulate(escapedAngularZ,
                          eventSummary.escapedAngularMomentumKilogramMetersSquaredPerSecond.coordinateZ);
    }

    summary.incomingMassKilograms = world::combined(incomingMassSum);
    summary.accretedCoreMassKilograms = world::combined(accretedCoreMassSum);
    summary.accretedIronMassKilograms = world::combined(accretedIronMassSum);
    summary.accretedSilicateMassKilograms = world::combined(accretedSilicateMassSum);
    summary.accretedVolatileMassKilograms = world::combined(accretedVolatileMassSum);
    summary.escapedMassKilograms = world::combined(escapedMassSum);
    summary.atmosphericEscapeMassKilograms = world::combined(atmosphericEscapeMassSum);
    summary.deliveredKineticEnergyJoules = world::combined(deliveredKineticEnergySum);
    summary.incomingEnthalpyJoules = world::combined(incomingEnthalpySum);
    summary.atmosphericHeatingEnergyJoules = world::combined(atmosphericHeatingEnergySum);
    summary.shockThermalEnergyJoules = world::combined(shockThermalEnergySum);
    summary.impactMeltVolumeCubicMeters = world::combined(impactMeltVolumeSum);
    summary.seismicRadiatedEnergyJoules = world::combined(seismicEnergySum);
    summary.ejectaAndExcavationEnergyJoules = world::combined(ejectaEnergySum);
    summary.escapedEjectaKineticEnergyJoules = world::combined(escapedEnergySum);
    summary.atmosphericEscapeKineticEnergyJoules = world::combined(atmosphericEscapeKineticEnergySum);
    summary.excavatedCrustMassKilograms = world::combined(excavatedCrustMassSum);
    summary.incomingLinearMomentumKilogramMetersPerSecond = {
        world::combined(incomingLinearX), world::combined(incomingLinearY), world::combined(incomingLinearZ)};
    summary.deliveredLinearMomentumKilogramMetersPerSecond = {
        world::combined(deliveredLinearX), world::combined(deliveredLinearY), world::combined(deliveredLinearZ)};
    summary.escapedLinearMomentumKilogramMetersPerSecond = {
        world::combined(escapedLinearX), world::combined(escapedLinearY), world::combined(escapedLinearZ)};
    summary.escapedLinearMomentumBoundKilogramMetersPerSecond = world::combined(escapedLinearBoundSum);
    summary.incomingAngularMomentumKilogramMetersSquaredPerSecond = {
        world::combined(incomingAngularX), world::combined(incomingAngularY), world::combined(incomingAngularZ)};
    summary.deliveredAngularMomentumKilogramMetersSquaredPerSecond = {
        world::combined(deliveredAngularX), world::combined(deliveredAngularY), world::combined(deliveredAngularZ)};
    summary.escapedAngularMomentumKilogramMetersSquaredPerSecond = {
        world::combined(escapedAngularX), world::combined(escapedAngularY), world::combined(escapedAngularZ)};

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

    targetCatalog.cumulativeBolideCount += summary.incomingBolideCount;
    targetCatalog.cumulativeImpactorAccretedMassKilograms += summary.accretedIronMassKilograms +
                                                             summary.accretedSilicateMassKilograms +
                                                             summary.accretedVolatileMassKilograms;
    targetCatalog.cumulativeImpactorDeliveredKineticEnergyJoules += summary.deliveredKineticEnergyJoules;
    targetCatalog.cumulativeImpactMeltVolumeCubicMeters += summary.impactMeltVolumeCubicMeters;
    if (atmosphereMutatedInBatch && targetColumns.parameters.enableAtmosphere) {
        const double finalMeanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
            targetColumns.grid->cellSolidAnglesSteradians, targetColumns.surfaceTemperatureKelvin,
            globalMeanSurfaceTemperature, workQueue);
        columnAtmosphere::refreshRadiativeAtmosphereState(targetColumns.atmosphere,
                                                          targetColumns.parameters.surfaceGravityMetersPerSecondSquared,
                                                          std::clamp(finalMeanSurfaceTemperature, 50.0, 6000.0));
    }
    if (needsTransactionalCandidate) {
        columns = std::move(candidateStorage);
        if (newlyCreatedOut != nullptr) {
            newlyCreatedOut->firstNewMacroCraterIndex = initialMacroCraterIndex;
            newlyCreatedOut->arrivalTimesSeconds = std::move(candidateArrivalTimes);
        }
    }
    return summary;
}

[[nodiscard]] std::expected<ColumnImpactStepSummary, std::string> applyIncomingColumnBolidesInternal(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    NewlyCreatedMacroCraters* newlyCreatedOut, std::stop_token cancellation, core::WorkQueue* workQueue,
    bool enforceTransactionalCopy) {
    if (auto valid = validateCatalogStructureForEvolution(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column impacts evolution requires a positive step duration");
    }
    const auto events = generateColumnBolideEventsInInterval(columns, interval);
    return applyColumnBolideEventsInternal(columns, events, newlyCreatedOut, cancellation, workQueue,
                                           enforceTransactionalCopy);
}

std::expected<ColumnImpactStepSummary, std::string> applyIncomingColumnBolides(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval,
    NewlyCreatedMacroCraters* newlyCreatedOut, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return applyIncomingColumnBolidesInternal(columns, interval, newlyCreatedOut, cancellation, workQueue, true);
}

std::expected<ColumnImpactStepSummary, std::string> applyIncomingColumnBolidesToCandidate(
    planetColumns::PlanetColumns& candidateColumns, const time::PhysicalInterval& interval,
    NewlyCreatedMacroCraters* newlyCreatedOut, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return applyIncomingColumnBolidesInternal(candidateColumns, interval, newlyCreatedOut, cancellation, workQueue,
                                              false);
}

std::expected<ColumnImpactStepSummary, std::string> applyBolideImpactEventsToCandidate(
    planetColumns::PlanetColumns& candidateColumns, std::span<const crustalImpacts::PhysicalBolideImpactEvent> events,
    NewlyCreatedMacroCraters* newlyCreatedOut, std::stop_token cancellation, core::WorkQueue* workQueue) {
    return applyColumnBolideEventsInternal(candidateColumns, events, newlyCreatedOut, cancellation, workQueue, false);
}

std::expected<ColumnImpactStepSummary, std::string> evolveColumnImpacts(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue, const ColumnImpactSurfaceResurfacing& surfaceResurfacing) {
    NewlyCreatedMacroCraters newlyCreated{};
    auto summary = applyIncomingColumnBolides(columns, interval, &newlyCreated, cancellation, workQueue);
    if (!summary) {
        return summary;
    }
    if (auto evolved = advectAndRelaxColumnImpactCatalog(columns, interval, surfaceResurfacing, &newlyCreated,
                                                         cancellation, workQueue);
        !evolved) {
        return std::unexpected(std::move(evolved.error()));
    }
    return summary;
}

} // namespace derivean::simulation::columnImpacts
