#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/AdvanceLiveSeismicSystem.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/InjectBolideImpactHeat.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-session/fn/BolideTargetSampling.hpp"
#include "surface-session/fn/CoupleSurfaceHazards.hpp"
#include "surface-session/schema/SurfaceSessionCouplingTarget.hpp"

#include <algorithm>
#include <cmath>
#include <expected>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <string>
#include <utility>

namespace derivean::engine::surfaceSession {

struct GuardedLiveHazardStepResult {
    bool deferredForBoundaryCandidate = false;
    bool bolideCraterExcavated = false;
    bool seismicTerrainChanged = false;
};

// Advances live surface bolides only when runController has no active planetary boundary candidate so in-memory
// bolide ledgers and event identifiers are never partially mutated or detached while background computation runs.
template <class Controller, class EnsureSeismicSystem>
[[nodiscard]] std::expected<GuardedLiveHazardStepResult, std::string> advanceGuardedLiveBolideStep(
    Controller& runController, surfaceBolides::LiveSurfaceBolideSystem& liveBolideSystem,
    EnsureSeismicSystem&& ensureLiveSeismicSystem, const planetRun::Snapshot& snapshot,
    const surfaceBolides::ExactBolideTimestamp& targetTimestamp, const SurfaceSessionCouplingTarget& target,
    double deltaSeconds) {
    GuardedLiveHazardStepResult result{};
    if (target.relief == nullptr || !(*target.relief) || target.explorer == nullptr || !(deltaSeconds > 0.0)) {
        return result;
    }
    const auto liveCommitGuard = runController.tryAcquireLiveHistoryCommitGuard();
    if (!liveCommitGuard) {
        result.deferredForBoundaryCandidate = true;
        return result;
    }

    const auto previousCraterLedger = liveBolideSystem.craterLedger;
    const auto previousTimestamp = liveBolideSystem.currentTimestamp;
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const glm::dvec3 observerDirectionUnit = surfaceExplorer::surfaceGroundDirection(*target.explorer, radiusMeters);
    const double gravityMetersPerSecondSquared = resolvePlanetSurfaceGravityMetersPerSecondSquared(snapshot);
    const double escapeVelocityMetersPerSecond =
        computePlanetEscapeVelocityMetersPerSecond(gravityMetersPerSecondSquared, radiusMeters);

    struct SnapshotBolideTargetSamplerContext {
        const planetRun::Snapshot* snapshot = nullptr;
        double gravityMetersPerSecondSquared = 0.0;
        double escapeVelocityMetersPerSecond = 0.0;
    };

    const SnapshotBolideTargetSamplerContext targetSamplerContext{
        .snapshot = &snapshot,
        .gravityMetersPerSecondSquared = gravityMetersPerSecondSquared,
        .escapeVelocityMetersPerSecond = escapeVelocityMetersPerSecond,
    };
    const auto sampleTargetAtDirection = [&targetSamplerContext](const core::Vector3Double& directionUnit) {
        return sampleSnapshotImpactTargetProperties(*targetSamplerContext.snapshot,
                                                    targetSamplerContext.gravityMetersPerSecondSquared,
                                                    targetSamplerContext.escapeVelocityMetersPerSecond, directionUnit);
    };
    static_assert(sizeof(sampleTargetAtDirection) <= sizeof(void*));
    const core::Vector3Double observerUnit{observerDirectionUnit.x, observerDirectionUnit.y, observerDirectionUnit.z};
    auto outcome = surfaceBolides::advanceLiveSurfaceBolideSystem(
        liveBolideSystem, targetTimestamp, **target.relief, sampleTargetAtDirection(observerUnit),
        sharedBolideSpeciesCatalog(), observerDirectionUnit, atmosphericPressureScale,
        liveBolideSystem.forcedWatchEventIdentifier, nullptr, sampleTargetAtDirection);
    if (auto committed = surfaceBolides::commitLiveSurfaceBolideHistoryBatch(runController, liveBolideSystem, outcome);
        !committed) {
        liveBolideSystem.craterLedger = previousCraterLedger;
        liveBolideSystem.currentTimestamp = previousTimestamp;
        return std::unexpected(std::move(committed.error()));
    }

    if (outcome.craterLedgerChanged || outcome.thermalCoolingBucketChanged) {
        const auto previousRelief = *target.relief;
        *target.relief = surfaceExplorer::attachLiveBolideCraterLedger(*target.relief, liveBolideSystem.craterLedger);
        if (outcome.craterLedgerChanged) {
            result.bolideCraterExcavated = true;
            if (!target.explorer->flying && previousRelief && *target.relief) {
                surfaceExplorer::reconcileSurfaceSupport(*target.explorer, radiusMeters, *previousRelief,
                                                         **target.relief);
            }
            if (target.surfaceFlowStore != nullptr) {
                if (auto* activePatch = surfaceFlowPatch::activePersistentSurfaceFlowTile(*target.surfaceFlowStore);
                    activePatch != nullptr && activePatch->hasActiveMobileFlow) {
                    bool heatedAnyCell = false;
                    for (const auto& newCrater : outcome.newlyImpactedCraters) {
                        heatedAnyCell |=
                            surfaceFlowPatch::injectBolideImpactHeatIntoSurfaceFlowPatch(*activePatch, newCrater);
                    }
                    if (heatedAnyCell) {
                        activePatch->snapshot = surfaceFlowPatch::publishLocalSurfaceFlowSnapshot(*activePatch);
                        *target.relief =
                            surfaceExplorer::attachLocalSurfaceFlowSnapshot(*target.relief, activePatch->snapshot);
                    }
                }
            }
        }
    }

    if (!outcome.newlyImpactedEvents.empty() || !outcome.landedIntoLiquidEjecta.empty()) {
        seismicMechanics::LiveSeismicSystem& seismicSystem = ensureLiveSeismicSystem();
        surfaceBolides::LiveSurfaceBolideStepOutcome fallbackBolideOutcome{};
        bool fallbackCraterLedgerChanged = false;
        const auto preFallbackCraterLedger = liveBolideSystem.craterLedger;
        coupleBolideImpactsToSeismicsAndFlow(snapshot, outcome, target, &liveBolideSystem, seismicSystem,
                                             fallbackBolideOutcome, fallbackCraterLedgerChanged);
        if (!fallbackBolideOutcome.pendingHistoryEvents.empty()) {
            if (auto committedFallback = surfaceBolides::commitLiveSurfaceBolideHistoryBatch(
                    runController, liveBolideSystem, fallbackBolideOutcome);
                !committedFallback) {
                liveBolideSystem.craterLedger = preFallbackCraterLedger;
                return std::unexpected(std::move(committedFallback.error()));
            }
        }
        if (fallbackCraterLedgerChanged && liveBolideSystem.craterLedger) {
            *target.relief =
                surfaceExplorer::attachLiveBolideCraterLedger(*target.relief, liveBolideSystem.craterLedger);
            // Both 2.5D and 3D collision paths selectively invalidate affected regions on liveBolideLedgerRevision.
            result.bolideCraterExcavated = true;
        }
    }
    return result;
}

// Advances live surface seismics only when runController has no active planetary boundary candidate so seismic
// fissures, melt donor withdrawals, and rockfall talus never partial-commit or detach while computing runs.
template <class Controller>
[[nodiscard]] std::expected<GuardedLiveHazardStepResult, std::string> advanceGuardedLiveSeismicStep(
    Controller& runController, seismicMechanics::LiveSeismicSystem& liveSeismicSystem,
    const planetRun::Snapshot& snapshot, const liveSurfaceTime::ExactLiveSurfaceTimestamp& targetTimestamp,
    const SurfaceSessionCouplingTarget& target, double deltaSeconds, double localGravityMetersPerSecondSquared,
    glm::dvec3& seismicCameraDisplacementChartMetersOut, double playerImpulseDeltaSeconds = -1.0) {
    GuardedLiveHazardStepResult result{};
    if (target.relief == nullptr || !(*target.relief) || target.explorer == nullptr || !(deltaSeconds > 0.0)) {
        return result;
    }
    const auto liveCommitGuard = runController.tryAcquireLiveHistoryCommitGuard();
    if (!liveCommitGuard) {
        result.deferredForBoundaryCandidate = true;
        return result;
    }

    const auto previousSeismicLedger = liveSeismicSystem.seismicLedger;
    const auto previousTimestamp = liveSeismicSystem.currentTimestamp;
    const double radiusMeters = std::max(snapshot.reference.meanSurfaceRadiusMeters, 1.0);
    const double atmosphericPressureScale = readSnapshotAtmosphericPressureScale(snapshot);
    auto outcome = seismicMechanics::advanceLiveSeismicSystem(
        liveSeismicSystem, targetTimestamp, &snapshot, **target.relief, *target.explorer, atmosphericPressureScale);
    if (auto committed = seismicMechanics::commitLiveSeismicHistoryBatch(runController, liveSeismicSystem, outcome);
        !committed) {
        liveSeismicSystem.seismicLedger = previousSeismicLedger;
        liveSeismicSystem.currentTimestamp = previousTimestamp;
        return std::unexpected(std::move(committed.error()));
    }
    const auto preFallbackSeismicLedger = liveSeismicSystem.seismicLedger;
    seismicMechanics::LiveSeismicStepOutcome fallbackOutcome{};
    applySeismicOutcomeToSurfaceAndFlow(target, &snapshot, &liveSeismicSystem, outcome, radiusMeters,
                                        result.seismicTerrainChanged, &fallbackOutcome);
    if (!fallbackOutcome.pendingHistoryEvents.empty()) {
        if (auto committedFallback =
                seismicMechanics::commitLiveSeismicHistoryBatch(runController, liveSeismicSystem, fallbackOutcome);
            !committedFallback) {
            liveSeismicSystem.seismicLedger = preFallbackSeismicLedger;
            *target.relief = surfaceExplorer::attachLiveSeismicLedger(*target.relief, liveSeismicSystem.seismicLedger);
            return std::unexpected(std::move(committedFallback.error()));
        }
    }

    const auto& motion = liveSeismicSystem.latestObserverGroundMotion;
    const double altitudeAttenuation =
        target.explorer->flying ? std::exp(-std::max(target.explorer->altitudeMeters, 0.0) / 18.0) : 1.0;
    seismicCameraDisplacementChartMetersOut = motion.displacementChartMeters * altitudeAttenuation;
    if (!target.explorer->flying && target.explorer->grounded &&
        motion.peakGroundAccelerationMetersPerSecondSquared > 0.15) {
        const double rawImpulseDeltaSeconds =
            (std::isfinite(playerImpulseDeltaSeconds) && playerImpulseDeltaSeconds >= 0.0) ? playerImpulseDeltaSeconds
                                                                                           : deltaSeconds;
        const double impulseStepSeconds = std::min(rawImpulseDeltaSeconds, 0.05);
        target.explorer->horizontalVelocityMetersPerSecond +=
            glm::dvec2{motion.accelerationChartMetersPerSecondSquared.x,
                       motion.accelerationChartMetersPerSecondSquared.z} *
            (0.35 * impulseStepSeconds);
        const double verticalLift =
            motion.accelerationChartMetersPerSecondSquared.y - localGravityMetersPerSecondSquared;
        if (verticalLift > 0.0) {
            target.explorer->radialVelocityMetersPerSecond += verticalLift * impulseStepSeconds;
        }
        result.seismicTerrainChanged = true;
    }
    return result;
}

} // namespace derivean::engine::surfaceSession
