#pragma once

#include "live-surface-time/fn/GeologicalEpochTransition.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveStratifiedTileForcing.hpp"
#include "stratified-daytime-coupling/fn/InternalLiveTileHazardEvents.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepInputs.hpp"
#include "stratified-daytime-coupling/schema/LiveStratifiedDaytimeStepOutcome.hpp"
#include "stratified-daytime-coupling/schema/StratifiedDaytimeSessionState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cstdint>
#include <memory>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] inline double computeStepNetFluidBoundaryFluxKilograms(
    const CoupledDaytimeBoundaryFluxes& fluxes) noexcept {
    return fluxes.rainfallInflowCarrierFluidMassKilograms + fluxes.continuumRechargeInflowCarrierFluidMassKilograms +
           fluxes.surfaceFlowOpenBoundaryFluidMassKilograms - fluxes.uncoupledSurfaceRunoffFluidMassKilograms -
           fluxes.externalSeepageOutflowFluidMassKilograms - fluxes.evaporatedCarrierFluidMassKilograms -
           fluxes.weatheredExportCarrierFluidMassKilograms - fluxes.landslideExportCarrierFluidMassKilograms -
           fluxes.aeolianExportCarrierFluidMassKilograms - fluxes.impactorEscapeCarrierFluidMassKilograms -
           fluxes.ballisticExportCarrierFluidMassKilograms;
}

inline void commitPendingTileEventApplications(StratifiedDaytimeSessionState& sessionState,
                                               const PendingTileEventApplications& pending,
                                               LiveStratifiedDaytimeStepOutcome& outcomeInOut) {
    for (const auto& bolideKey : pending.bolideCraterKeys) {
        if (sessionState.appliedBolideCraterEvents.insert(bolideKey).second) {
            ++outcomeInOut.newlyAppliedBolideCraterCount;
        }
    }
    for (const auto& [seismicKey, peakAcceleration] : pending.seismicWavePeakAccelerations) {
        auto& recordedPeak = sessionState.appliedSeismicWavePeakAccelerations[seismicKey];
        if (peakAcceleration > recordedPeak) {
            recordedPeak = peakAcceleration;
            ++outcomeInOut.newlyAppliedSeismicWaveCount;
        }
    }
}

inline void synchronizeDaytimeSessionWithRelief(StratifiedDaytimeSessionState& sessionState,
                                                const surfaceExplorer::SurfaceRelief& relief) {
    const std::uint64_t nextRunIdentity = relief.sourceRunIdentity;
    const std::uint64_t nextMatterRevision = relief.sourceMatterRevision;
    const bool nextHasTimestamp = relief.hasSourceTimestamp;
    const auto nextTimestamp = relief.sourceTimestamp;
    const auto nextTimeMode = relief.sourceTimeMode;
    const bool sameRun = (sessionState.sourceRunIdentity != 0U) && (sessionState.sourceRunIdentity == nextRunIdentity);
    const bool matterRevisionChanged = (sessionState.sourceMatterRevision != nextMatterRevision);

    if (sameRun && !matterRevisionChanged) {
        const bool sameRevisionClockJumped =
            sessionState.hasSourceTimestamp && nextHasTimestamp &&
            liveSurfaceTime::isGeologicalEpochJump(true, true, sessionState.lastSourceTimestamp, nextTimestamp,
                                                   nextTimeMode, false);
        if (!sameRevisionClockJumped) {
            if (nextHasTimestamp) {
                sessionState.lastSourceTimestamp = nextTimestamp;
                sessionState.hasSourceTimestamp = true;
            }
            sessionState.lastSourceTimeMode = nextTimeMode;
            return;
        }
    }

    const bool preserveAcrossDayTime =
        sameRun && nextTimeMode == simulation::time::TimeMode::DayTime &&
        !(sessionState.hasSourceTimestamp && nextHasTimestamp &&
          liveSurfaceTime::isGeologicalEpochJump(true, true, sessionState.lastSourceTimestamp, nextTimestamp,
                                                 nextTimeMode, matterRevisionChanged));
    if (preserveAcrossDayTime) {
        sessionState.sourceMatterRevision = nextMatterRevision;
        if (nextHasTimestamp) {
            sessionState.lastSourceTimestamp = nextTimestamp;
            sessionState.hasSourceTimestamp = true;
        }
        sessionState.lastSourceTimeMode = nextTimeMode;
        if (!sessionState.surfaceFlowDissolvedSolutesByTileKey.empty()) {
            decltype(sessionState.surfaceFlowDissolvedSolutesByTileKey) rekeyedSolutes{};
            for (auto& [tileKey, solutes] : sessionState.surfaceFlowDissolvedSolutesByTileKey) {
                surfaceFlowPatch::WorldSurfaceFlowTileKey updatedKey = tileKey;
                updatedKey.sourceMatterRevision = nextMatterRevision;
                rekeyedSolutes.emplace(updatedKey, std::move(solutes));
            }
            sessionState.surfaceFlowDissolvedSolutesByTileKey = std::move(rekeyedSolutes);
        }
        return;
    }

    sessionState.sourceRunIdentity = nextRunIdentity;
    sessionState.sourceMatterRevision = nextMatterRevision;
    sessionState.lastSourceTimestamp = nextHasTimestamp ? nextTimestamp : liveSurfaceTime::ExactLiveSurfaceTimestamp{};
    sessionState.lastSourceTimeMode = nextTimeMode;
    sessionState.hasSourceTimestamp = nextHasTimestamp;
    sessionState.sessionElapsedPhysicalSeconds = 0.0;
    sessionState.quantumAccumulatorSeconds = 0.0;
    sessionState.completedCanonicalQuantumCount = 0U;
    sessionState.recordedBolideCraters.clear();
    sessionState.recordedBolideCraterIdentifiers.clear();
    sessionState.recordedQuanta.clear();
    sessionState.appliedBolideCraterEvents.clear();
    sessionState.appliedSeismicWavePeakAccelerations.clear();
    sessionState.surfaceFlowDissolvedSolutesByTileKey.clear();
}

[[nodiscard]] inline std::vector<std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>>
collectOrderedActiveSessionTiles(const stratifiedContinuum::StratifiedMatterVolumeTileCache& tileCache,
                                 const glm::dvec3& observerDirectionUnit, double planetRadiusMeters,
                                 const surfaceFlowPatch::LocalSurfaceFlowPatch* activeSurfaceFlowPatch) {
    glm::dvec3 sphereEast{1.0, 0.0, 0.0};
    glm::dvec3 sphereNorth{0.0, 0.0, 1.0};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(observerDirectionUnit, sphereEast, sphereNorth);
    constexpr double minimumNearFieldSearchHalfExtentMeters = 96.0;
    double searchHalfExtentMeters = minimumNearFieldSearchHalfExtentMeters;
    if (activeSurfaceFlowPatch != nullptr && activeSurfaceFlowPatch->gridSideCells > 0U &&
        activeSurfaceFlowPatch->cellSpacingMeters > 0.0) {
        const double patchHalfExtent = 0.5 * static_cast<double>(activeSurfaceFlowPatch->gridSideCells) *
                                       activeSurfaceFlowPatch->cellSpacingMeters;
        searchHalfExtentMeters = std::max(searchHalfExtentMeters, patchHalfExtent + 32.0);
    }

    std::vector<std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>> tiles =
        tileCache.collectResidentTilesOverlappingChartBounds(
            sphereEast, observerDirectionUnit, -sphereNorth, planetRadiusMeters,
            {-searchHalfExtentMeters, -searchHalfExtentMeters}, {searchHalfExtentMeters, searchHalfExtentMeters});

    if (activeSurfaceFlowPatch != nullptr && activeSurfaceFlowPatch->gridSideCells > 0U &&
        activeSurfaceFlowPatch->cellSpacingMeters > 0.0 && activeSurfaceFlowPatch->planetRadiusMeters > 0.0) {
        const double patchHalfExtent = 0.5 * static_cast<double>(activeSurfaceFlowPatch->gridSideCells) *
                                       activeSurfaceFlowPatch->cellSpacingMeters;
        const auto patchTiles = tileCache.collectResidentTilesOverlappingChartBounds(
            activeSurfaceFlowPatch->eastAxisUnit, activeSurfaceFlowPatch->centerDirectionUnit,
            activeSurfaceFlowPatch->southAxisUnit, activeSurfaceFlowPatch->planetRadiusMeters,
            {-patchHalfExtent, -patchHalfExtent}, {patchHalfExtent, patchHalfExtent});
        tiles.insert(tiles.end(), patchTiles.begin(), patchTiles.end());
    }

    std::sort(tiles.begin(), tiles.end(), [](const auto& left, const auto& right) noexcept {
        return std::tie(left->key.cubeFaceIndex, left->key.tileIndexEast, left->key.tileIndexNorth) <
               std::tie(right->key.cubeFaceIndex, right->key.tileIndexEast, right->key.tileIndexNorth);
    });
    tiles.erase(std::unique(tiles.begin(), tiles.end(),
                            [](const auto& left, const auto& right) noexcept {
                                return left->key == right->key;
                            }),
                tiles.end());
    return tiles;
}

[[nodiscard]] inline std::uint64_t advanceCanonicalSessionClockAndRecordQuanta(
    StratifiedDaytimeSessionState& sessionState, const LiveStratifiedDaytimeStepInputs& inputs) {
    constexpr double quantumBoundaryEpsilonSeconds = 1.0e-9 * canonicalDaytimeQuantumSeconds;
    sessionState.quantumAccumulatorSeconds += inputs.stepDeltaSeconds;
    std::uint64_t newlyMintedQuanta = 0U;
    while (sessionState.quantumAccumulatorSeconds + quantumBoundaryEpsilonSeconds >= canonicalDaytimeQuantumSeconds) {
        sessionState.quantumAccumulatorSeconds =
            std::max(0.0, sessionState.quantumAccumulatorSeconds - canonicalDaytimeQuantumSeconds);
        ++sessionState.completedCanonicalQuantumCount;
        const std::uint64_t quantumIndex = sessionState.completedCanonicalQuantumCount;
        const double effectivePhysicalEndSeconds = static_cast<double>(quantumIndex) * canonicalDaytimeQuantumSeconds;
        sessionState.sessionElapsedPhysicalSeconds = effectivePhysicalEndSeconds;
        if (newlyMintedQuanta == 0U) {
            recordBolideCratersForQuantum(sessionState, inputs.liveBolideCraterLedger, quantumIndex);
        }
        sessionState.recordedQuanta.push_back(
            captureRecordedDaytimeQuantumEntry(quantumIndex, effectivePhysicalEndSeconds, inputs));
        while (sessionState.recordedQuanta.size() > maximumRecordedDaytimeSessionQuanta) {
            sessionState.recordedQuanta.pop_front();
        }
        ++newlyMintedQuanta;
    }
    return newlyMintedQuanta;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
