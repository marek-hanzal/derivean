#include "stratified-daytime-coupling/fn/AdvanceLiveStratifiedDaytimeSession.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CatchUpStratifiedTileToQuantum.hpp"
#include "stratified-daytime-coupling/fn/CoupleOverlappingStratifiedTilesWithSurfaceFlow.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveDaytimeSessionHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

LiveStratifiedDaytimeStepOutcome advanceLiveStratifiedDaytimeSession(StratifiedDaytimeSessionState& sessionState,
                                                                     const LiveStratifiedDaytimeStepInputs& inputs) {
    LiveStratifiedDaytimeStepOutcome outcome{};
    if (inputs.relief == nullptr || !inputs.relief->stratifiedContinuumCache ||
        !std::isfinite(inputs.stepDeltaSeconds) || !(inputs.stepDeltaSeconds >= 0.0) ||
        !std::isfinite(inputs.planetRadiusMeters) || !(inputs.planetRadiusMeters > 0.0)) {
        return outcome;
    }

    const double directionLength = glm::length(inputs.observerDirectionUnit);
    if (!std::isfinite(directionLength) || directionLength <= 1.0e-12) {
        return outcome;
    }
    const glm::dvec3 observerUnit = inputs.observerDirectionUnit / directionLength;

    detail::synchronizeDaytimeSessionWithRelief(sessionState, *inputs.relief);
    const std::uint64_t batchStartQuantum = sessionState.completedCanonicalQuantumCount;
    const std::uint64_t newlyMintedQuanta = detail::advanceCanonicalSessionClockAndRecordQuanta(sessionState, inputs);
    const std::uint64_t targetQuantum = sessionState.completedCanonicalQuantumCount;

    auto& tileCache = *inputs.relief->stratifiedContinuumCache;
    static_cast<void>(tileCache.restoreArchivedExplicitTilesCoveringDirection(observerUnit));
    if (inputs.activeSurfaceFlowPatch != nullptr) {
        static_cast<void>(tileCache.restoreArchivedExplicitTilesCoveringDirection(
            inputs.activeSurfaceFlowPatch->centerDirectionUnit));
    }
    if (inputs.ensureNearFieldTiles) {
        static_cast<void>(ensureNearFieldStratifiedMatterVolumeTiles(inputs.relief, observerUnit,
                                                                     inputs.planetRadiusMeters, inputs.workQueue));
    }
    if (!tileCache.hasAnyResidentActiveTile()) {
        return outcome;
    }

    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> orderedTiles =
        detail::collectOrderedActiveSessionTiles(tileCache, observerUnit, inputs.planetRadiusMeters,
                                                 inputs.activeSurfaceFlowPatch);
    if (orderedTiles.empty()) {
        return outcome;
    }
    outcome.activeTileCount = orderedTiles.size();

    const std::uint64_t catchUpTargetQuantum = (newlyMintedQuanta > 0U) ? batchStartQuantum : targetQuantum;
    if (catchUpTargetQuantum > 0U) {
        for (auto& tile : orderedTiles) {
            if (tileCache.queryTileLastAdvancedQuantum(tile->key) < catchUpTargetQuantum) {
                const bool caughtUp = catchUpStratifiedTileToQuantum(tileCache, tile, inputs.relief, sessionState,
                                                                     catchUpTargetQuantum, inputs.workQueue, outcome);
                outcome.allTileStepsAccepted = outcome.allTileStepsAccepted && caughtUp;
                if (auto refreshed = tileCache.findResidentTileByKey(tile->key)) {
                    tile = std::move(refreshed);
                }
            }
        }
    }
    if (newlyMintedQuanta == 0U || sessionState.recordedQuanta.empty()) {
        return outcome;
    }

    const bool hasCoupledSurfaceFlow = inputs.activeSurfaceFlowPatch != nullptr &&
                                       inputs.activeSurfaceFlowPatch->sharedGraph != nullptr &&
                                       !inputs.activeSurfaceFlowPatch->state.cells.empty();
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>>* persistentSolutes = nullptr;
    if (hasCoupledSurfaceFlow) {
        auto& soluteBuffer = sessionState.surfaceFlowDissolvedSolutesByTileKey[inputs.activeSurfaceFlowPatch->tileKey];
        if (soluteBuffer.size() != inputs.activeSurfaceFlowPatch->state.cells.size()) {
            soluteBuffer.assign(inputs.activeSurfaceFlowPatch->state.cells.size(),
                                std::array<double, maximumReactiveSoluteSpeciesCount>{});
        }
        persistentSolutes = &soluteBuffer;
    }

    world::CompensatedSum infiltratedSum{};
    world::CompensatedSum springSum{};
    world::CompensatedSum netFluidBoundarySum{};
    world::CompensatedSum solidifiedSum{};
    world::CompensatedSum landslideSum{};
    world::CompensatedSum deflatedSum{};
    world::CompensatedSum impactorSum{};
    world::accumulate(infiltratedSum, outcome.totalInfiltratedFluidMassKilograms);
    world::accumulate(springSum, outcome.totalSpringDischargedFluidMassKilograms);
    world::accumulate(netFluidBoundarySum, outcome.totalNetFluidBoundaryFluxKilograms);
    world::accumulate(solidifiedSum, outcome.totalSolidifiedCarrierFluidMassKilograms);
    world::accumulate(landslideSum, outcome.totalLandslideMovedSolidMassKilograms);
    world::accumulate(deflatedSum, outcome.totalAerodynamicDeflatedSolidMassKilograms);
    world::accumulate(impactorSum, outcome.totalImpactorExcavatedSolidMassKilograms);

    const detail::MultiTileSurfaceFlowPartition sharedFlowPartition =
        hasCoupledSurfaceFlow
            ? detail::buildMultiTileSurfaceFlowPartition(orderedTiles, inputs.activeSurfaceFlowPatch, inputs.workQueue)
            : detail::MultiTileSurfaceFlowPartition{};

    const std::uint64_t firstRetainedQuantum = sessionState.recordedQuanta.front().quantumIndex;
    for (std::uint64_t quantumIndex = batchStartQuantum + 1U; quantumIndex <= targetQuantum; ++quantumIndex) {
        if (quantumIndex < firstRetainedQuantum) {
            continue;
        }
        const std::size_t entryOffset = static_cast<std::size_t>(quantumIndex - firstRetainedQuantum);
        if (entryOffset >= sessionState.recordedQuanta.size()) {
            break;
        }
        const RecordedDaytimeQuantumEntry& recordedQuantum = sessionState.recordedQuanta[entryOffset];
        if (quantumIndex > batchStartQuantum + 1U) {
            for (auto& tile : orderedTiles) {
                if (auto refreshed = tileCache.findResidentTileByKey(tile->key)) {
                    tile = std::move(refreshed);
                }
            }
        }

        std::vector<StratifiedDaytimeStepParameters> perTileParameters{};
        perTileParameters.reserve(orderedTiles.size());
        std::vector<detail::PendingTileEventApplications> pendingApplicationsByTile(orderedTiles.size());
        for (std::size_t tileIndex = 0U; tileIndex < orderedTiles.size(); ++tileIndex) {
            perTileParameters.push_back(detail::buildRecordedQuantumTileDaytimeStepParameters(
                *orderedTiles[tileIndex], inputs.relief, recordedQuantum, sessionState, hasCoupledSurfaceFlow,
                inputs.workQueue, nullptr, pendingApplicationsByTile[tileIndex]));
        }

        std::vector<std::uint8_t> tileStepAcceptedFlags{};
        const LiveStratifiedDaytimeStepOutcome quantumOutcome = coupleOverlappingStratifiedTilesWithSurfaceFlow(
            tileCache, orderedTiles, perTileParameters, inputs.activeSurfaceFlowPatch, persistentSolutes,
            canonicalDaytimeQuantumSeconds, inputs.advanceSurfaceFlowHydrodynamics, inputs.surfaceFlowSubstepCount,
            inputs.workQueue, &tileStepAcceptedFlags, quantumIndex, recordedQuantum.effectivePhysicalEndSeconds,
            hasCoupledSurfaceFlow ? &sharedFlowPartition : nullptr);

        outcome.steppedAnyTile = outcome.steppedAnyTile || quantumOutcome.steppedAnyTile;
        outcome.allTileStepsAccepted = outcome.allTileStepsAccepted && quantumOutcome.allTileStepsAccepted;
        outcome.anyTileMutated = outcome.anyTileMutated || quantumOutcome.anyTileMutated;
        outcome.surfaceFlowModified = outcome.surfaceFlowModified || quantumOutcome.surfaceFlowModified;
        outcome.activeTileCount = std::max(outcome.activeTileCount, quantumOutcome.activeTileCount);
        outcome.mutatedTileCount = std::max(outcome.mutatedTileCount, quantumOutcome.mutatedTileCount);
        outcome.dirtyVolumetricBrickCount += quantumOutcome.dirtyVolumetricBrickCount;
        outcome.maximumRelativeMassError =
            std::max(outcome.maximumRelativeMassError, quantumOutcome.maximumRelativeMassError);
        world::accumulate(infiltratedSum, quantumOutcome.totalInfiltratedFluidMassKilograms);
        world::accumulate(springSum, quantumOutcome.totalSpringDischargedFluidMassKilograms);
        world::accumulate(netFluidBoundarySum, quantumOutcome.totalNetFluidBoundaryFluxKilograms);
        world::accumulate(solidifiedSum, quantumOutcome.totalSolidifiedCarrierFluidMassKilograms);
        world::accumulate(landslideSum, quantumOutcome.totalLandslideMovedSolidMassKilograms);
        world::accumulate(deflatedSum, quantumOutcome.totalAerodynamicDeflatedSolidMassKilograms);
        world::accumulate(impactorSum, quantumOutcome.totalImpactorExcavatedSolidMassKilograms);
        outcome.totalCoseismicCollapsedSpanCount += quantumOutcome.totalCoseismicCollapsedSpanCount;
        for (const auto& debris : quantumOutcome.collapsedDebrisRecords) {
            outcome.collapsedDebrisRecords.push_back(debris);
        }
        for (std::size_t tileIndex = 0U; tileIndex < orderedTiles.size(); ++tileIndex) {
            if (tileIndex < tileStepAcceptedFlags.size() && tileStepAcceptedFlags[tileIndex] != 0U) {
                detail::commitPendingTileEventApplications(sessionState, pendingApplicationsByTile[tileIndex], outcome);
            }
        }
    }

    outcome.totalInfiltratedFluidMassKilograms = world::combined(infiltratedSum);
    outcome.totalSpringDischargedFluidMassKilograms = world::combined(springSum);
    outcome.totalNetFluidBoundaryFluxKilograms = world::combined(netFluidBoundarySum);
    outcome.totalSolidifiedCarrierFluidMassKilograms = world::combined(solidifiedSum);
    outcome.totalLandslideMovedSolidMassKilograms = world::combined(landslideSum);
    outcome.totalAerodynamicDeflatedSolidMassKilograms = world::combined(deflatedSum);
    outcome.totalImpactorExcavatedSolidMassKilograms = world::combined(impactorSum);
    return outcome;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
