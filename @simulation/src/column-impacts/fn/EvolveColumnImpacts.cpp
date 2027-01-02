#include "column-impacts/fn/EvolveColumnImpacts.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-impacts/fn/AccumulateColumnBolideLedger.hpp"
#include "column-impacts/fn/ApplyColumnImpactBasin.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-impacts/fn/ValidateColumnImpactCatalog.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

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

    thread_local scratchMemory::ManagedThreadLocalScratch<ColumnImpactApplicationWorkspace>
        threadLocalWorkspaceScratch{};
    ColumnImpactApplicationWorkspace& threadLocalWorkspace = threadLocalWorkspaceScratch.get();
    ColumnBolideBatchAccumulator accumulator{};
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
        detail::accumulateBolideEventIntoBatch(eventSummary, summary, accumulator);
    }

    detail::finalizeBolideBatchSummary(accumulator, summary);
    detail::commitBolideBatchLedger(targetColumns, summary);
    if (atmosphereMutatedInBatch && targetColumns.parameters.enableAtmosphere) {
        const double finalMeanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
            targetColumns.grid->cellSolidAnglesSteradians, targetColumns.surfaceTemperatureKelvin,
            globalMeanSurfaceTemperature, workQueue);
        const double spatialSurfaceWaterMass =
            columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(targetColumns, workQueue);
        columnAtmosphere::refreshRadiativeAtmosphereState(
            targetColumns.atmosphere, targetColumns.parameters.surfaceGravityMetersPerSecondSquared,
            std::clamp(finalMeanSurfaceTemperature, 50.0, 6000.0), 0.09, spatialSurfaceWaterMass);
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

} // namespace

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
