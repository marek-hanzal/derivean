#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"

#include "history/service/CausalHistoryLedger.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/ClassifyBolideMeteorite.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceBolides {

LiveSurfaceBolideStepOutcome advanceLiveSurfaceBolideSystem(
    LiveSurfaceBolideSystem& system, const ExactBolideTimestamp& targetTimestamp,
    const surfaceExplorer::SurfaceRelief& relief,
    const simulation::crustalImpacts::LocalImpactTargetProperties& defaultTarget,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog, const glm::dvec3& observerDirectionUnit,
    double atmosphericPressureScale, std::uint64_t forcedWatchEventIdentifier,
    simulation::history::CausalHistoryLedger* historyLedger,
    const std::function<simulation::crustalImpacts::LocalImpactTargetProperties(const core::Vector3Double&)>&
        sampleTargetAtDirection) {
    LiveSurfaceBolideStepOutcome outcome{};
    const double totalDeltaSeconds = bolideTimestampDifferenceSeconds(targetTimestamp, system.currentTimestamp);
    if (!system.initialized || !(totalDeltaSeconds > 0.0)) {
        return outcome;
    }
    simulation::history::CausalHistoryLedger* effectiveHistoryLedger =
        historyLedger != nullptr ? historyLedger : system.historyLedger;

    const std::uint64_t effectiveWatchIdentifier =
        forcedWatchEventIdentifier != 0U ? forcedWatchEventIdentifier : system.forcedWatchEventIdentifier;
    const double observerLength = glm::length(observerDirectionUnit);
    const glm::dvec3 normalizedObserver =
        observerLength > 1.0e-6 ? (observerDirectionUnit / observerLength) : glm::dvec3{0.0, 1.0, 0.0};

    detail::activateForecastedBolidesInHorizon(system, targetTimestamp, totalDeltaSeconds, relief, defaultTarget,
                                               speciesCatalog, normalizedObserver, atmosphericPressureScale,
                                               effectiveWatchIdentifier, sampleTargetAtDirection);

    if (system.incomingBolides.empty() && system.ejectaVoxels.empty() && !system.craterLedger) {
        system.currentTimestamp = targetTimestamp;
        return outcome;
    }

    const ExactBolideTimestamp previousTimestamp = system.currentTimestamp;
    const std::int64_t previousThermalBucket = liveSurfaceTime::computeLiveSurfaceThermalBucketIndex(
        previousTimestamp, craterFloorThermalCoolingBucketSeconds);
    const bool wasWarmBeforeStep = anyLiveBolideCraterVisiblyIncandescent(system.craterLedger.get(), previousTimestamp);
    system.currentTimestamp = targetTimestamp;

    detail::LiveBolideStepMutationState mutationState{};
    surfaceExplorer::SurfaceRelief effectiveRelief = relief;
    const std::size_t initialEjectaCount = system.ejectaVoxels.size();
    std::optional<std::vector<ActiveBallisticEjectaVoxel>> prePruneEjectaBackup;
    const bool openedProcessedCandidate = !system.processedImpactEventIdentifiers.hasActiveCandidate();
    if (openedProcessedCandidate) {
        system.processedImpactEventIdentifiers.beginCandidate();
    }
    std::vector<std::uint64_t> processedIdentifiersThisStep;
    std::vector<std::size_t> impactedIncomingIndices;
    const auto abortMandatoryWrite = [&](std::string errorMessage) -> LiveSurfaceBolideStepOutcome {
        for (const std::size_t incomingIndex : impactedIncomingIndices) {
            if (incomingIndex < system.incomingBolides.size()) {
                system.incomingBolides[incomingIndex].impacted = false;
            }
        }
        for (const std::uint64_t identifier : processedIdentifiersThisStep) {
            system.processedImpactEventIdentifierIndex.erase(identifier);
        }
        if (openedProcessedCandidate) {
            system.processedImpactEventIdentifiers.rollbackCandidate();
        }
        if (prePruneEjectaBackup.has_value()) {
            system.ejectaVoxels = std::move(*prePruneEjectaBackup);
        } else if (system.ejectaVoxels.size() > initialEjectaCount) {
            system.ejectaVoxels.resize(initialEjectaCount);
        }
        system.currentTimestamp = previousTimestamp;
        LiveSurfaceBolideStepOutcome failedOutcome{};
        failedOutcome.mandatoryWriteFailed = true;
        failedOutcome.historyCommitError = std::move(errorMessage);
        return failedOutcome;
    };

    std::vector<ActiveBallisticEjectaVoxel> newlyLandedLiquidMeteorites;
    for (std::size_t incomingIndex = 0U; incomingIndex < system.incomingBolides.size(); ++incomingIndex) {
        auto& bolide = system.incomingBolides[incomingIndex];
        if (bolide.impacted) {
            continue;
        }
        const double remainingSeconds =
            bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
        if (defaultTarget.surfaceAtmosphericDensityKilogramsPerCubicMeter > 0.0 &&
            std::isfinite(defaultTarget.atmosphericScaleHeightMeters) &&
            defaultTarget.atmosphericScaleHeightMeters > 0.0 && !(bolide.forecast.atmosphericScaleHeightMeters > 0.0)) {
            bolide.atmosphericScaleHeightMeters =
                detail::resolveSafeAtmosphericScaleHeightMeters(defaultTarget.atmosphericScaleHeightMeters);
        }
        bolide.atmosphericPressureScale = std::max(atmosphericPressureScale, 0.0);
        bolide.currentWorldPositionMeters = evaluateIncomingBolideWorldPositionMeters(
            bolide, system.currentTimestamp, system.surfaceGravityMetersPerSecondSquared);
        const double altitudeAboveGroundMeters =
            std::max(0.0, glm::length(bolide.currentWorldPositionMeters) -
                              (system.planetRadiusMeters + bolide.groundElevationMeters));
        const double instantaneousSpeedMetersPerSecond =
            detail::evaluateIncomingBolideInstantaneousSpeedMetersPerSecond(
                bolide, remainingSeconds, system.surfaceGravityMetersPerSecondSquared);
        const BolideMeteoriteProfile activeMeteoriteProfile =
            describeBolideMeteoriteProfile(resolveEffectiveBolideMeteoriteClass(bolide.forecast));
        bolide.surfaceTemperatureKelvin = detail::evaluateApproachHeatingTemperatureKelvin(
            altitudeAboveGroundMeters, instantaneousSpeedMetersPerSecond, bolide.atmosphericPressureScale,
            bolide.atmosphericScaleHeightMeters, system.surfaceGravityMetersPerSecondSquared,
            static_cast<double>(activeMeteoriteProfile.radiativeEmissivity));

        if (remainingSeconds <= 0.0) {
            bolide.impacted = true;
            impactedIncomingIndices.push_back(incomingIndex);
            bolide.currentWorldPositionMeters = bolide.impactGroundWorldPositionMeters;
            if (!detail::hasProcessedEvent(system, bolide.forecast.eventIdentifier)) {
                processedIdentifiersThisStep.push_back(bolide.forecast.eventIdentifier);
            }
            detail::recordProcessedImpactEvent(system, bolide.forecast.eventIdentifier);
            if (system.forcedWatchEventIdentifier == bolide.forecast.eventIdentifier) {
                system.forcedWatchEventIdentifier = 0U;
            }
            if (auto impactError = detail::resolveImpactedSurfaceBolideEvent(
                    system, bolide, normalizedObserver, defaultTarget, speciesCatalog, effectiveRelief, mutationState,
                    outcome, prePruneEjectaBackup, newlyLandedLiquidMeteorites);
                impactError) {
                return abortMandatoryWrite(std::move(*impactError));
            }
        }
    }

    if (const LiveBolideCraterLedger* checkLedger =
            mutationState.mutableLedger ? mutationState.mutableLedger.get() : system.craterLedger.get();
        checkLedger != nullptr) {
        for (std::size_t craterIndex = 0U; craterIndex < checkLedger->craters.size(); ++craterIndex) {
            const auto& crater = checkLedger->craters[craterIndex];
            const int targetStep = evaluateBolideCraterExcavationStep(crater, system.currentTimestamp);
            if (targetStep > crater.lastCommittedExcavationStep) {
                auto& ledger = mutationState.ensureMutableLedger(system);
                ledger.craters[craterIndex].lastCommittedExcavationStep = targetStep;
                mutationState.ledgerGeometryModified = true;
            }
        }
    }

    if (auto ejectaError = detail::advanceLiveBolideEjectaVoxels(system, effectiveRelief, mutationState, outcome,
                                                                 newlyLandedLiquidMeteorites);
        ejectaError) {
        return abortMandatoryWrite(std::move(*ejectaError));
    }

    if (effectiveHistoryLedger != nullptr && !outcome.pendingHistoryEvents.empty()) {
        auto committed =
            effectiveHistoryLedger->recordEventBatch(outcome.pendingHistoryEvents, system.sourceRunIdentity, 0U);
        if (!committed) {
            return abortMandatoryWrite(std::move(committed.error()));
        }
        outcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
        detail::applyCommittedBolideHistoryBindings(mutationState.mutableLedger.get(), system.ejectaVoxels, outcome,
                                                    *committed);
        outcome.pendingHistoryEvents.clear();
        outcome.pendingHistoryBindings.clear();
    }
    if (openedProcessedCandidate) {
        system.processedImpactEventIdentifiers.commitCandidate();
    }

    std::erase_if(system.incomingBolides, [](const ActiveIncomingBolide& entry) noexcept {
        return entry.impacted;
    });
    detail::compactActiveEjectaAndRemapLiquidPackets(system.ejectaVoxels, outcome.landedIntoLiquidEjecta);

    if (mutationState.ledgerGeometryModified) {
        auto& ledger = mutationState.ensureMutableLedger(system);
        ++ledger.ledgerRevision;
        ledger.currentTimestamp = system.currentTimestamp;
        outcome.craterLedgerChanged = true;
    }

    const std::int64_t nextThermalBucket = liveSurfaceTime::computeLiveSurfaceThermalBucketIndex(
        system.currentTimestamp, craterFloorThermalCoolingBucketSeconds);
    const LiveBolideCraterLedger* activeLedgerPointer =
        mutationState.mutableLedger ? mutationState.mutableLedger.get() : system.craterLedger.get();
    const bool hasWarmCrater = anyLiveBolideCraterVisiblyIncandescent(activeLedgerPointer, system.currentTimestamp);
    const bool cooledBelowThresholdOnStep = wasWarmBeforeStep && !hasWarmCrater;
    if (mutationState.mutableLedger || hasWarmCrater || cooledBelowThresholdOnStep) {
        auto& ledger = mutationState.ensureMutableLedger(system);
        ledger.currentTimestamp = system.currentTimestamp;
        if ((hasWarmCrater && nextThermalBucket > previousThermalBucket) || cooledBelowThresholdOnStep) {
            ++ledger.thermalBucketRevision;
            outcome.thermalCoolingBucketChanged = true;
        }
        system.craterLedger = std::move(mutationState.mutableLedger);
    }

    if (!system.incomingBolides.empty() || !system.ejectaVoxels.empty() || outcome.craterLedgerChanged ||
        outcome.thermalCoolingBucketChanged) {
        ++system.visualRevision;
    }
    return outcome;
}

} // namespace derivean::engine::surfaceBolides
