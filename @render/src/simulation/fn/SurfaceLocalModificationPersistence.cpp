// Cohesive physical-location persistent modified surface site lifecycle, GPU-only incremental timeline
// evolution (including orbital macro-warp radiative cooling), bounded run-length event archiving (#137),
// bounded LRU snapshot eviction, and 3-state domain materialization synchronization (#113, 1031 lines).
#include "simulation/fn/SurfaceLocalModificationPersistence.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceModificationDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace derivean::render::simulation {

namespace {

constexpr std::size_t kMaximumHotPersistentSiteSnapshots = 4U;
// Maximum combined extent around a canonical site anchor so every clustered modification stays strictly
// inside Domain 0's +/-32 m fine footprint with an 8 m safety margin (#113).
constexpr double kMaximumDomainZeroClusterExtentMeters = 24.0;
constexpr std::uint64_t kArchivedTimelineModificationEpochSentinel = (std::numeric_limits<std::uint64_t>::max)();

double computeGreatCircleDistanceMeters(
    const derivean::simulation::math::Vector3Double& firstDirection,
    const derivean::simulation::math::Vector3Double& secondDirection,
    double planetRadiusMeters
) noexcept {
    const double cosineAngle = std::clamp(
        derivean::simulation::math::computeDotProduct(firstDirection, secondDirection),
        -1.0,
        1.0
    );
    return std::acos(cosineAngle) * planetRadiusMeters;
}

bool doesModificationDisturbMobileFluid(
    const engine::voxel::SurfaceLocalModification& modification,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial
) noexcept {
    if (std::abs(modification.fluidDepthDeltaMeters) > 1.0e-5f) {
        return true;
    }
    auto targetMaterial = primaryFluidMaterial;
    if (modification.overrideGpuMaterialIndex >= 0.0f) {
        const std::uint32_t materialSlot = static_cast<std::uint32_t>(
            std::clamp(std::lround(static_cast<double>(modification.overrideGpuMaterialIndex)), 0L, 127L)
        );
        if (materialSlot >= 64U) {
            return true;
        }
        targetMaterial = derivean::simulation::material::decodeGpuMaterialTableIndex(materialSlot);
        const auto& materialProperties = derivean::simulation::material::getMaterialProperties(targetMaterial);
        if (materialProperties.rheologyModel != derivean::simulation::material::RheologyModel::RigidSolid) {
            return true;
        }
    }
    if (modification.overrideTemperatureKelvin >= 0.0f) {
        const auto thermodynamicMaterial =
            derivean::simulation::material::resolveThermodynamicMaterialIdentifier(targetMaterial);
        const auto& materialProperties = derivean::simulation::material::getMaterialProperties(thermodynamicMaterial);
        if (materialProperties.solidusTemperatureKelvin > 0.0 &&
            static_cast<double>(modification.overrideTemperatureKelvin) > materialProperties.solidusTemperatureKelvin) {
            return true;
        }
        if (materialProperties.rheologyModel != derivean::simulation::material::RheologyModel::RigidSolid) {
            return true;
        }
    }
    (void)planetConfiguration;
    return false;
}

double computeSiteEffectiveInfluenceRadiusMeters(
    const PersistentModifiedSurfaceSite& site,
    const SurfaceRegionPersistenceState& persistence,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    std::uint64_t targetEventIndex
) noexcept {
    const double baseRadiusMeters = std::max(site.influenceRadiusMeters, 0.5);
    if (!site.hasMobileFluidDisturbance) {
        return baseRadiusMeters;
    }
    double elapsedLiveSeconds = accumulateLiveElapsedSecondsInCommittedLedgerRange(
        site.archivedPreWarpEvents,
        0ULL,
        computeCommittedSimulationEventCount(site.archivedPreWarpEvents)
    );
    const std::uint64_t clampedTargetEvents = std::min<std::uint64_t>(
        targetEventIndex,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents)
    );
    elapsedLiveSeconds += accumulateLiveElapsedSecondsInCommittedLedgerRange(
        persistence.committedSimulationEvents,
        site.creationEventIndex,
        clampedTargetEvents
    );
    if (elapsedLiveSeconds <= 0.0) {
        return baseRadiusMeters;
    }
    // Shallow-water gravity-wave celerity c = sqrt(g * h_D0) (Airy 1845) bounds physical wave propagation
    // around a mobile fluid disturbance during live steps, capped at Domain 3 half-span (16,384 m).
    const double gravity = std::max(planetConfiguration.surfaceGravityMetersPerSecondSquared, 0.0);
    const double domainZeroDepthMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0]);
    const double shallowWaterWaveSpeedMetersPerSecond = std::sqrt(gravity * domainZeroDepthMeters);
    constexpr double kDomainThreeHalfSpanMeters = 256.0 * 64.0;
    const double waveSpreadMarginMeters =
        std::min(kDomainThreeHalfSpanMeters, shallowWaterWaveSpeedMetersPerSecond * elapsedLiveSeconds);
    return baseRadiusMeters + waveSpreadMarginMeters;
}

std::size_t computeDueModificationCountAtEvent(
    const PersistentModifiedSurfaceSite& site,
    std::uint64_t targetEventIndex
) noexcept {
    std::size_t dueCount = 0U;
    for (const auto& modification : site.modifications) {
        if (modification.appliedOrbitalMacroEpoch == kArchivedTimelineModificationEpochSentinel ||
            modification.appliedEventIndex <= targetEventIndex) {
            ++dueCount;
        }
    }
    return dueCount;
}

struct SiteDomainCompositePlan {
    std::uint32_t compositeDomainMask = 0U;
    std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount> nextDomainStates{0U, 0U, 0U, 0U};
    std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount> nextMaterializedModificationCounts{0U, 0U, 0U, 0U};
};

SiteDomainCompositePlan buildSiteDomainCompositePlan(
    const PersistentModifiedSurfaceSite& site,
    double distanceMeters,
    double effectiveRadiusMeters,
    std::size_t dueModificationCount,
    bool forceAllOverlappingDomains
) noexcept {
    SiteDomainCompositePlan plan{};
    plan.nextDomainStates = site.domainMaterializationState;
    plan.nextMaterializedModificationCounts = site.materializedModificationCountPerDomain;
    if (dueModificationCount == 0U) {
        return plan;
    }
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double halfSpanMeters = 256.0 * spacingMeters;
        if (distanceMeters > halfSpanMeters + effectiveRadiusMeters + 2.0 * spacingMeters) {
            plan.nextDomainStates[domainIndex] = PersistentModifiedSurfaceSite::kDomainAbsent;
            plan.nextMaterializedModificationCounts[domainIndex] = 0U;
            continue;
        }
        const bool fitsFullyInsideDomain =
            (distanceMeters + effectiveRadiusMeters + 2.0 * spacingMeters <= halfSpanMeters) ||
            (effectiveRadiusMeters >= halfSpanMeters && distanceMeters <= 0.25 * halfSpanMeters);
        const std::uint8_t currentState = site.domainMaterializationState[domainIndex];
        const bool hasNewerDueModification =
            site.materializedModificationCountPerDomain[domainIndex] < dueModificationCount;
        const bool needsComposite =
            forceAllOverlappingDomains ||
            (currentState == PersistentModifiedSurfaceSite::kDomainAbsent) ||
            (currentState == PersistentModifiedSurfaceSite::kDomainPartiallyMaterialized && fitsFullyInsideDomain) ||
            hasNewerDueModification;
        if (needsComposite) {
            plan.compositeDomainMask |= (1U << domainIndex);
            plan.nextDomainStates[domainIndex] = fitsFullyInsideDomain
                ? PersistentModifiedSurfaceSite::kDomainFullyMaterialized
                : PersistentModifiedSurfaceSite::kDomainPartiallyMaterialized;
            plan.nextMaterializedModificationCounts[domainIndex] = dueModificationCount;
        }
    }
    return plan;
}

void evictExcessHotPersistentSiteSnapshots(
    SurfaceRegionPersistenceState& persistence,
    const PersistentModifiedSurfaceSite* protectedSite
) noexcept {
    std::size_t hotCount = 0U;
    for (const auto& site : persistence.persistentModifiedSites) {
        if (site.hasEvolvedSnapshot) {
            ++hotCount;
        }
    }
    while (hotCount > kMaximumHotPersistentSiteSnapshots) {
        PersistentModifiedSurfaceSite* oldestEvictable = nullptr;
        for (auto& site : persistence.persistentModifiedSites) {
            if (!site.hasEvolvedSnapshot || &site == protectedSite) {
                continue;
            }
            if (oldestEvictable == nullptr || site.lastUsedSequenceNumber < oldestEvictable->lastUsedSequenceNumber) {
                oldestEvictable = &site;
            }
        }
        if (oldestEvictable == nullptr) {
            break;
        }
        oldestEvictable->hasEvolvedSnapshot = false;
        oldestEvictable->evolvedArchivedEventCursor = 0U;
        oldestEvictable->evolvedEventIndex = 0ULL;
        oldestEvictable->evolvedModificationCount = 0U;
        oldestEvictable->evolvedSurfaceCellStates.clear();
        oldestEvictable->evolvedSurfaceCellStates.shrink_to_fit();
        --hotCount;
    }
}

bool dispatchSingleTimelineEventForSite(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& siteAnchor,
    const CommittedSimulationEvent& committedEvent
) noexcept {
    const auto eventStartClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        committedEvent.startElapsedClock,
        committedEvent.startElapsedSeconds
    );
    if (committedEvent.isRadiativeCoolingEvent) {
        dispatchSurfaceRadiativeCoolingPassWithClock(
            commandBuffer,
            resources,
            worldState,
            siteAnchor,
            eventStartClock,
            committedEvent.deltaSeconds
        );
    } else {
        dispatchSurfaceStep(
            commandBuffer,
            resources,
            worldState,
            siteAnchor,
            eventStartClock,
            committedEvent.deltaSeconds
        );
    }
    return resources.failedSurfaceWriteCommandBuffer != commandBuffer;
}

bool ensurePersistentSiteEvolvedToEventOnGpu(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    PersistentModifiedSurfaceSite& site,
    std::uint64_t requestedTargetEventIndex
) {
    const std::uint64_t clampedTargetEventIndex = std::min<std::uint64_t>(
        requestedTargetEventIndex,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents)
    );
    const std::uint64_t targetArchivedEventCount = computeCommittedSimulationEventCount(site.archivedPreWarpEvents);
    std::size_t dueModificationCount = 0U;
    for (const auto& modification : site.modifications) {
        if (modification.appliedOrbitalMacroEpoch == kArchivedTimelineModificationEpochSentinel ||
            modification.appliedEventIndex <= clampedTargetEventIndex) {
            ++dueModificationCount;
        }
    }

    if (site.hasEvolvedSnapshot &&
        site.evolvedArchivedEventCursor == targetArchivedEventCount &&
        site.evolvedEventIndex == clampedTargetEventIndex &&
        site.evolvedModificationCount == dueModificationCount &&
        site.evolvedSurfaceCellStates.size() == engine::gpu::gpuSurfaceTotalCellCount) {
        site.lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
        return true;
    }
    if (resources.gpuDevice == nullptr) {
        return false;
    }

    advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);

    std::vector<engine::gpu::GpuSurfaceCellState> savedActiveSurfaceStates;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> savedActiveLedger{};
    SurfaceAnchorInteriorColumn savedActiveInteriorColumn{};
    const auto savedRemainderEastMeters = resources.domainShiftRemainderEastMeters;
    const auto savedRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
    const std::uint32_t savedActiveSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    const std::uint32_t savedActiveBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    const std::uint32_t savedActiveAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
    if (!downloadActiveSurfaceAndLedger(
            resources, savedActiveSurfaceStates, savedActiveLedger, savedActiveInteriorColumn
        )) {
        return false;
    }

    auto restoreActiveLiveSurface = [&]() noexcept {
        resources.activeSurfaceBufferIndex = savedActiveSurfaceBufferIndex;
        resources.activeDomainBoundaryLedgerBufferIndex = savedActiveBoundaryLedgerBufferIndex;
        resources.activeSurfaceAnchorInteriorBufferIndex = savedActiveAnchorInteriorBufferIndex;
        resources.domainShiftRemainderEastMeters = savedRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = savedRemainderNorthMeters;
        uploadActiveSurfaceAndLedger(
            resources, savedActiveSurfaceStates, savedActiveLedger, savedActiveInteriorColumn, true
        );
    };

    const bool hasPendingUnappliedArchivedModification =
        site.evolvedModificationCount < dueModificationCount &&
        site.modifications[site.evolvedModificationCount].appliedOrbitalMacroEpoch ==
            kArchivedTimelineModificationEpochSentinel &&
        site.modifications[site.evolvedModificationCount].appliedEventIndex < site.evolvedArchivedEventCursor;
    const bool hasPendingUnappliedCurrentModification =
        site.evolvedModificationCount < dueModificationCount &&
        site.modifications[site.evolvedModificationCount].appliedOrbitalMacroEpoch !=
            kArchivedTimelineModificationEpochSentinel &&
        site.modifications[site.evolvedModificationCount].appliedEventIndex < site.evolvedEventIndex;
    const bool canResumeExistingSnapshot =
        site.hasEvolvedSnapshot &&
        site.evolvedArchivedEventCursor <= targetArchivedEventCount &&
        site.evolvedEventIndex <= clampedTargetEventIndex &&
        site.evolvedModificationCount <= dueModificationCount &&
        site.evolvedSurfaceCellStates.size() == engine::gpu::gpuSurfaceTotalCellCount &&
        !hasPendingUnappliedArchivedModification &&
        !hasPendingUnappliedCurrentModification &&
        (site.evolvedArchivedEventCursor == targetArchivedEventCount || site.evolvedEventIndex == 0ULL);

    std::uint64_t archivedEventCursor = 0ULL;
    std::uint64_t eventCursor = site.creationEventIndex;
    std::size_t archivedEventRunIndexHint = 0U;
    std::size_t currentEventRunIndexHint = 0U;
    std::size_t modificationCursor = 0U;
    resources.domainShiftRemainderEastMeters.fill(0.0);
    resources.domainShiftRemainderNorthMeters.fill(0.0);

    if (canResumeExistingSnapshot) {
        if (!uploadActiveSurfaceAndLedger(
                resources,
                site.evolvedSurfaceCellStates,
                site.evolvedBoundaryLedger,
                site.evolvedInteriorColumn,
                false
            )) {
            restoreActiveLiveSurface();
            return false;
        }
        archivedEventCursor = site.evolvedArchivedEventCursor;
        eventCursor = site.evolvedEventIndex;
        modificationCursor = site.evolvedModificationCount;
    } else {
        const engine::gpu::SurfacePlanetSpatialPatch* spatialPatchPointer =
            site.creationSpatialPatch.hasSpatialSamples ? &site.creationSpatialPatch : nullptr;
        engine::gpu::SurfacePlanetSpatialPatch reconstructedSpatialPatch{};
        if (spatialPatchPointer == nullptr && site.hasCreationSpatialPatch) {
            reconstructedSpatialPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                worldState.planetGrid,
                worldState.planetConfiguration,
                site.canonicalAnchor,
                site.creationPlanetSnapshotEpoch,
                persistence.recordedPlanetCellSnapshots
            );
            if (reconstructedSpatialPatch.hasSpatialSamples) {
                spatialPatchPointer = &reconstructedSpatialPatch;
            }
        }
        if (spatialPatchPointer == nullptr) {
            reconstructedSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.currentPlanetState,
                site.canonicalAnchor
            );
            if (reconstructedSpatialPatch.hasSpatialSamples) {
                spatialPatchPointer = &reconstructedSpatialPatch;
            }
        }
        if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
                resources,
                worldState.planetConfiguration,
                site.creationAnchorSpecificEnthalpyEquivalentKelvin,
                site.creationPrimaryMaterial,
                site.canonicalAnchor,
                site.creationElapsedTimeSeconds,
                site.creationThermalColumnDepthMeters,
                spatialPatchPointer,
                site.creationInteriorColumn,
                false
            )) {
            restoreActiveLiveSurface();
            return false;
        }
        archivedEventCursor = 0U;
        eventCursor = site.creationEventIndex;
        modificationCursor = 0U;
    }

    constexpr std::uint32_t kMaximumEventsPerBatch = 16U;
    while (archivedEventCursor < targetArchivedEventCount ||
           eventCursor < clampedTargetEventIndex ||
           modificationCursor < dueModificationCount) {
        SDL_GPUCommandBuffer* batchCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (batchCommandBuffer == nullptr) {
            restoreActiveLiveSurface();
            return false;
        }
        std::uint32_t eventsInBatch = 0U;
        bool batchFailed = false;
        while (eventsInBatch < kMaximumEventsPerBatch) {
            if (archivedEventCursor < targetArchivedEventCount) {
                if (modificationCursor < dueModificationCount) {
                    const auto& nextModification = site.modifications[modificationCursor];
                    if (nextModification.appliedOrbitalMacroEpoch == kArchivedTimelineModificationEpochSentinel &&
                        nextModification.appliedEventIndex <= static_cast<std::uint64_t>(archivedEventCursor)) {
                        if (!dispatchApplySurfaceLocalModification(
                                batchCommandBuffer,
                                resources,
                                worldState.planetConfiguration,
                                site.creationPrimaryMaterial,
                                site.canonicalAnchor,
                                nextModification
                            )) {
                            batchFailed = true;
                            break;
                        }
                        ++modificationCursor;
                        ++eventsInBatch;
                        continue;
                    }
                }
                if (archivedEventCursor < site.archivedPreWarpEvents.retainedStartEventIndex) {
                    archivedEventCursor =
                        std::min(targetArchivedEventCount, site.archivedPreWarpEvents.retainedStartEventIndex);
                    archivedEventRunIndexHint = 0U;
                    continue;
                }
                CommittedSimulationEvent archivedEvent{};
                if (readCommittedSimulationEventAt(
                        site.archivedPreWarpEvents,
                        archivedEventCursor,
                        archivedEvent,
                        &archivedEventRunIndexHint
                    )) {
                    if (!dispatchSingleTimelineEventForSite(
                        batchCommandBuffer,
                        resources,
                        worldState,
                        site.canonicalAnchor,
                        archivedEvent
                    )) {
                        batchFailed = true;
                        break;
                    }
                    ++eventsInBatch;
                }
                ++archivedEventCursor;
                continue;
            }

            if (modificationCursor < dueModificationCount) {
                const auto& nextModification = site.modifications[modificationCursor];
                const bool isArchivedModificationDue =
                    (nextModification.appliedOrbitalMacroEpoch == kArchivedTimelineModificationEpochSentinel);
                const bool isCurrentModificationDue =
                    (nextModification.appliedOrbitalMacroEpoch != kArchivedTimelineModificationEpochSentinel &&
                     nextModification.appliedEventIndex <= eventCursor);
                if (isArchivedModificationDue || isCurrentModificationDue) {
                    if (!dispatchApplySurfaceLocalModification(
                            batchCommandBuffer,
                            resources,
                            worldState.planetConfiguration,
                            site.creationPrimaryMaterial,
                            site.canonicalAnchor,
                            nextModification
                        )) {
                        batchFailed = true;
                        break;
                    }
                    ++modificationCursor;
                    ++eventsInBatch;
                    continue;
                }
            }
            if (eventCursor < clampedTargetEventIndex) {
                if (eventCursor < persistence.committedSimulationEvents.retainedStartEventIndex) {
                    eventCursor =
                        std::min(clampedTargetEventIndex, persistence.committedSimulationEvents.retainedStartEventIndex);
                    currentEventRunIndexHint = 0U;
                    continue;
                }
                CommittedSimulationEvent committedEvent{};
                if (readCommittedSimulationEventAt(
                        persistence.committedSimulationEvents,
                        eventCursor,
                        committedEvent,
                        &currentEventRunIndexHint
                    )) {
                    if (!dispatchSingleTimelineEventForSite(
                        batchCommandBuffer,
                        resources,
                        worldState,
                        site.canonicalAnchor,
                        committedEvent
                    )) {
                        batchFailed = true;
                        break;
                    }
                    ++eventsInBatch;
                }
                ++eventCursor;
                continue;
            }
            break;
        }
        if (batchFailed) {
            SDL_CancelGPUCommandBuffer(batchCommandBuffer);
            if (resources.failedSurfaceWriteCommandBuffer == batchCommandBuffer) {
                resources.failedSurfaceWriteCommandBuffer = nullptr;
            }
            restoreActiveLiveSurface();
            return false;
        }
        SDL_GPUFence* batchFence = SDL_SubmitGPUCommandBufferAndAcquireFence(batchCommandBuffer);
        if (batchFence == nullptr) {
            restoreActiveLiveSurface();
            return false;
        }
        SDL_WaitForGPUFences(resources.gpuDevice, true, &batchFence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, batchFence);
        if (eventsInBatch == 0U) {
            break;
        }
    }

    const bool downloadedEvolvedSite = downloadActiveSurfaceAndLedger(
        resources, site.evolvedSurfaceCellStates, site.evolvedBoundaryLedger, site.evolvedInteriorColumn
    );
    restoreActiveLiveSurface();
    if (!downloadedEvolvedSite) {
        return false;
    }

    site.hasEvolvedSnapshot = true;
    site.evolvedArchivedEventCursor = archivedEventCursor;
    site.evolvedEventIndex = clampedTargetEventIndex;
    site.evolvedModificationCount = modificationCursor;
    site.lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
    evictExcessHotPersistentSiteSnapshots(persistence, &site);
    return true;
}

} // namespace

bool commitLocalSurfaceModification(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceLocalModification& requestedModification
) {
    if (resources.gpuDevice == nullptr || requestedModification.radiusMeters <= 0.0) {
        return false;
    }
    // Replay owns the resident surface until arrival, and an orbital warp can supersede its epoch.
    if (persistence.replayState.isActive || worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch) {
        return false;
    }
    if (!hasCurrentPlanetSnapshot(resources, worldState) && !syncCurrentPlanetStateBlocking(resources, worldState)) {
        return false;
    }
    advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);

    // Match live physics while a camera reanchor is ahead of the resident GPU surface.
    const bool hasUnsyncedLiveSurfaceShift =
        std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
        std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6;
    const auto& committedSurfaceAnchor =
        hasUnsyncedLiveSurfaceShift ? persistence.activeRegionHistory.currentAnchor : worldState.surfaceAnchor;

    engine::voxel::SurfaceLocalModification recorded = requestedModification;
    recorded.centerUnitDirection = derivean::simulation::math::normalizeVector(requestedModification.centerUnitDirection);
    recorded.modificationIdentifier = ++persistence.nextLocalModificationIdentifier;
    recorded.appliedEventIndex = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    recorded.appliedShiftCount = persistence.activeRegionHistory.appliedShifts.size();
    recorded.appliedElapsedTimeSeconds = worldState.elapsedSimulationSeconds;
    recorded.appliedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!dispatchApplySurfaceLocalModification(
            commandBuffer,
            resources,
            worldState.planetConfiguration,
            worldState.currentPlanetState.primaryFluidMaterial,
            committedSurfaceAnchor,
            recorded
        )) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
            resources.failedSurfaceWriteCommandBuffer = nullptr;
        }
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);

    persistence.activeRegionHistory.appliedModifications.push_back(recorded);
    persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    for (auto& visitedHistory : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                visitedHistory.currentAnchor.anchorDirection,
                committedSurfaceAnchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            visitedHistory = persistence.activeRegionHistory;
            break;
        }
    }

    PersistentModifiedSurfaceSite* targetSite = nullptr;
    for (auto& existingSite : persistence.persistentModifiedSites) {
        const double offsetFromSiteCenter = computeGreatCircleDistanceMeters(
            existingSite.canonicalAnchor.anchorDirection,
            recorded.centerUnitDirection,
            planetRadiusMeters
        );
        if (offsetFromSiteCenter + recorded.radiusMeters <= kMaximumDomainZeroClusterExtentMeters) {
            targetSite = &existingSite;
            break;
        }
    }
    if (targetSite == nullptr) {
        const engine::voxel::SurfaceAnchor canonicalAnchor =
            engine::voxel::buildSurfaceAnchorAtDirection(worldState.planetGrid, recorded.centerUnitDirection);
        const std::uint64_t snapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
        const auto canonicalSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            canonicalAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch canonicalSpatialPatch =
            engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.currentPlanetState,
                canonicalAnchor,
                snapshotEpoch,
                persistence.recordedPlanetCellSnapshots
            );
        const SurfaceAnchorInteriorColumn canonicalInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, canonicalAnchor);

        PersistentModifiedSurfaceSite createdSite{};
        createdSite.canonicalAnchor = canonicalAnchor;
        createdSite.creationEventIndex = recorded.appliedEventIndex;
        createdSite.creationElapsedTimeSeconds = worldState.elapsedSimulationSeconds;
        createdSite.creationAnchorSpecificEnthalpyEquivalentKelvin =
            canonicalSample.specificEnthalpyEquivalentKelvin;
        createdSite.creationThermalColumnDepthMeters = canonicalSample.fluidDepthMeters;
        createdSite.creationPrimaryMaterial = worldState.currentPlanetState.primaryFluidMaterial;
        createdSite.creationInteriorColumn = canonicalInteriorColumn;
        createdSite.creationPlanetSnapshotEpoch = snapshotEpoch;
        createdSite.hasCreationSpatialPatch = canonicalSpatialPatch.hasSpatialSamples;
        createdSite.creationSpatialPatch = canonicalSpatialPatch;
        createdSite.influenceRadiusMeters = recorded.radiusMeters;
        persistence.persistentModifiedSites.push_back(std::move(createdSite));
        targetSite = &persistence.persistentModifiedSites.back();
    }

    const double offsetFromSiteCenter = computeGreatCircleDistanceMeters(
        targetSite->canonicalAnchor.anchorDirection,
        recorded.centerUnitDirection,
        planetRadiusMeters
    );
    targetSite->influenceRadiusMeters =
        std::max(targetSite->influenceRadiusMeters, offsetFromSiteCenter + recorded.radiusMeters);
    targetSite->hasMobileFluidDisturbance =
        targetSite->hasMobileFluidDisturbance ||
        doesModificationDisturbMobileFluid(
            recorded, worldState.planetConfiguration, worldState.currentPlanetState.primaryFluidMaterial
        );
    targetSite->latestModificationIdentifier =
        std::max(targetSite->latestModificationIdentifier, recorded.modificationIdentifier);
    targetSite->modifications.push_back(recorded);

    // Mark the newly edited site's overlapping domains materialized on the live surface buffer without
    // disturbing materialization states of unrelated distant sites (#113).
    const double distanceToActiveAnchor = computeGreatCircleDistanceMeters(
        committedSurfaceAnchor.anchorDirection,
        targetSite->canonicalAnchor.anchorDirection,
        planetRadiusMeters
    );
    const double effectiveRadiusMeters = computeSiteEffectiveInfluenceRadiusMeters(
        *targetSite, persistence, worldState.planetConfiguration, recorded.appliedEventIndex
    );
    const std::size_t dueCountAfterCommit = computeDueModificationCountAtEvent(*targetSite, recorded.appliedEventIndex);
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double halfSpanMeters = 256.0 * spacingMeters;
        if (distanceToActiveAnchor > halfSpanMeters + effectiveRadiusMeters + 2.0 * spacingMeters) {
            targetSite->domainMaterializationState[domainIndex] = PersistentModifiedSurfaceSite::kDomainAbsent;
            targetSite->materializedModificationCountPerDomain[domainIndex] = 0U;
        } else {
            const bool fitsFullyInsideDomain =
                (distanceToActiveAnchor + effectiveRadiusMeters + 2.0 * spacingMeters <= halfSpanMeters) ||
                (effectiveRadiusMeters >= halfSpanMeters && distanceToActiveAnchor <= 0.25 * halfSpanMeters);
            targetSite->domainMaterializationState[domainIndex] = fitsFullyInsideDomain
                ? PersistentModifiedSurfaceSite::kDomainFullyMaterialized
                : PersistentModifiedSurfaceSite::kDomainPartiallyMaterialized;
            targetSite->materializedModificationCountPerDomain[domainIndex] = dueCountAfterCommit;
        }
    }
    return true;
}

bool doesAnchorNeedPersistentSiteCompositing(
    const SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    std::uint64_t targetEventIndex,
    bool forceAllOverlappingDomains
) noexcept {
    if (persistence.persistentModifiedSites.empty()) {
        return false;
    }
    const std::uint64_t resolvedTargetEventIndex = std::min<std::uint64_t>(
        targetEventIndex,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents)
    );
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    for (const auto& site : persistence.persistentModifiedSites) {
        const std::size_t dueModificationCount =
            computeDueModificationCountAtEvent(site, resolvedTargetEventIndex);
        if (dueModificationCount == 0U) {
            continue;
        }
        const double distanceMeters = computeGreatCircleDistanceMeters(
            targetAnchor.anchorDirection,
            site.canonicalAnchor.anchorDirection,
            planetRadiusMeters
        );
        const double effectiveRadiusMeters = computeSiteEffectiveInfluenceRadiusMeters(
            site, persistence, worldState.planetConfiguration, resolvedTargetEventIndex
        );
        const SiteDomainCompositePlan compositePlan = buildSiteDomainCompositePlan(
            site, distanceMeters, effectiveRadiusMeters, dueModificationCount, forceAllOverlappingDomains
        );
        if (compositePlan.compositeDomainMask != 0U) {
            return true;
        }
    }
    return false;
}

void markLocalModificationMaterializedOnAnchor(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    std::uint64_t modificationIdentifier,
    std::uint64_t eventIndex
) noexcept {
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    for (auto& site : persistence.persistentModifiedSites) {
        std::size_t matchedModificationOrdinal = 0U;
        for (std::size_t modificationIndex = 0U; modificationIndex < site.modifications.size(); ++modificationIndex) {
            if (site.modifications[modificationIndex].modificationIdentifier == modificationIdentifier) {
                matchedModificationOrdinal = modificationIndex + 1U;
                break;
            }
        }
        if (matchedModificationOrdinal == 0U) {
            continue;
        }
        const double distanceMeters = computeGreatCircleDistanceMeters(
            activeAnchor.anchorDirection,
            site.canonicalAnchor.anchorDirection,
            planetRadiusMeters
        );
        const double effectiveRadiusMeters = computeSiteEffectiveInfluenceRadiusMeters(
            site, persistence, worldState.planetConfiguration, eventIndex
        );
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double halfSpanMeters = 256.0 * spacingMeters;
            if (distanceMeters > halfSpanMeters + effectiveRadiusMeters + 2.0 * spacingMeters) {
                site.domainMaterializationState[domainIndex] = PersistentModifiedSurfaceSite::kDomainAbsent;
                site.materializedModificationCountPerDomain[domainIndex] = 0U;
            } else {
                const bool fitsFullyInsideDomain =
                    (distanceMeters + effectiveRadiusMeters + 2.0 * spacingMeters <= halfSpanMeters) ||
                    (effectiveRadiusMeters >= halfSpanMeters && distanceMeters <= 0.25 * halfSpanMeters);
                site.domainMaterializationState[domainIndex] = fitsFullyInsideDomain
                    ? PersistentModifiedSurfaceSite::kDomainFullyMaterialized
                    : PersistentModifiedSurfaceSite::kDomainPartiallyMaterialized;
                site.materializedModificationCountPerDomain[domainIndex] = std::max(
                    site.materializedModificationCountPerDomain[domainIndex],
                    matchedModificationOrdinal
                );
            }
        }
        break;
    }
}

bool preparePersistentModifiedSitesForAnchor(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    std::uint64_t targetEventIndex,
    bool forceAllOverlappingDomains
) {
    if (persistence.persistentModifiedSites.empty()) {
        return true;
    }
    const std::uint64_t resolvedTargetEventIndex = std::min<std::uint64_t>(
        targetEventIndex,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents)
    );
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    bool allSucceeded = true;
    for (auto& site : persistence.persistentModifiedSites) {
        const std::size_t dueModificationCount =
            computeDueModificationCountAtEvent(site, resolvedTargetEventIndex);
        if (dueModificationCount == 0U) {
            continue;
        }
        const double distanceMeters = computeGreatCircleDistanceMeters(
            targetAnchor.anchorDirection,
            site.canonicalAnchor.anchorDirection,
            planetRadiusMeters
        );
        const double effectiveRadiusMeters = computeSiteEffectiveInfluenceRadiusMeters(
            site, persistence, worldState.planetConfiguration, resolvedTargetEventIndex
        );
        const SiteDomainCompositePlan compositePlan = buildSiteDomainCompositePlan(
            site, distanceMeters, effectiveRadiusMeters, dueModificationCount, forceAllOverlappingDomains
        );
        if (compositePlan.compositeDomainMask != 0U) {
            if (!ensurePersistentSiteEvolvedToEventOnGpu(
                    resources, persistence, worldState, site, resolvedTargetEventIndex
                )) {
                allSucceeded = false;
            }
        }
    }
    return allSucceeded;
}

bool compositePersistentModifiedSitesOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    bool forceAllOverlappingDomains,
    std::uint64_t targetEventIndex
) {
    if (persistence.persistentModifiedSites.empty()) {
        return true;
    }
    if (commandBuffer == nullptr) {
        return false;
    }
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    const std::uint64_t currentEventIndex = std::min<std::uint64_t>(
        targetEventIndex,
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents)
    );
    bool allSucceeded = true;
    for (auto& site : persistence.persistentModifiedSites) {
        const std::size_t dueModificationCount = computeDueModificationCountAtEvent(site, currentEventIndex);
        if (dueModificationCount == 0U) {
            continue;
        }
        const double distanceMeters = computeGreatCircleDistanceMeters(
            activeAnchor.anchorDirection,
            site.canonicalAnchor.anchorDirection,
            planetRadiusMeters
        );
        const double effectiveRadiusMeters = computeSiteEffectiveInfluenceRadiusMeters(
            site, persistence, worldState.planetConfiguration, currentEventIndex
        );
        const SiteDomainCompositePlan compositePlan = buildSiteDomainCompositePlan(
            site, distanceMeters, effectiveRadiusMeters, dueModificationCount, forceAllOverlappingDomains
        );
        if (compositePlan.compositeDomainMask == 0U) {
            site.domainMaterializationState = compositePlan.nextDomainStates;
            site.materializedModificationCountPerDomain = compositePlan.nextMaterializedModificationCounts;
            continue;
        }
        if (!site.hasEvolvedSnapshot) {
            allSucceeded = false;
            continue;
        }
        if (!dispatchCompositeSinglePersistentSite(
                commandBuffer, resources, site, activeAnchor, effectiveRadiusMeters, compositePlan.compositeDomainMask
            )) {
            allSucceeded = false;
            continue;
        }
        site.domainMaterializationState = compositePlan.nextDomainStates;
        site.materializedModificationCountPerDomain = compositePlan.nextMaterializedModificationCounts;
    }
    return allSucceeded;
}

void refreshPersistentSiteMaterializationFlags(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& activeAnchor,
    std::uint64_t maximumBakedModificationIdentifier
) noexcept {
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    const std::uint64_t currentEventIndex = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    for (auto& site : persistence.persistentModifiedSites) {
        if (site.latestModificationIdentifier > maximumBakedModificationIdentifier) {
            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
            site.materializedModificationCountPerDomain.fill(0U);
            continue;
        }
        const std::size_t dueModificationCount = computeDueModificationCountAtEvent(site, currentEventIndex);
        const double distanceMeters = computeGreatCircleDistanceMeters(
            activeAnchor.anchorDirection,
            site.canonicalAnchor.anchorDirection,
            planetRadiusMeters
        );
        const double effectiveRadiusMeters = computeSiteEffectiveInfluenceRadiusMeters(
            site, persistence, worldState.planetConfiguration, currentEventIndex
        );
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
            const double halfSpanMeters = 256.0 * spacingMeters;
            if (distanceMeters > halfSpanMeters + effectiveRadiusMeters + 2.0 * spacingMeters) {
                site.domainMaterializationState[domainIndex] = PersistentModifiedSurfaceSite::kDomainAbsent;
                site.materializedModificationCountPerDomain[domainIndex] = 0U;
            } else {
                const bool fitsFullyInsideDomain =
                    (distanceMeters + effectiveRadiusMeters + 2.0 * spacingMeters <= halfSpanMeters) ||
                    (effectiveRadiusMeters >= halfSpanMeters && distanceMeters <= 0.25 * halfSpanMeters);
                site.domainMaterializationState[domainIndex] = fitsFullyInsideDomain
                    ? PersistentModifiedSurfaceSite::kDomainFullyMaterialized
                    : PersistentModifiedSurfaceSite::kDomainPartiallyMaterialized;
                site.materializedModificationCountPerDomain[domainIndex] = dueModificationCount;
            }
        }
    }
}

void recordOrbitalMacroWarpStepForPersistentSites(
    SurfaceRegionPersistenceState& persistence,
    const derivean::simulation::time::SimulationClock& stepStartClock,
    double stepDeltaSeconds
) {
    if (persistence.persistentModifiedSites.empty() || stepDeltaSeconds <= 0.0) {
        return;
    }
    const double stepStartElapsedSeconds = derivean::simulation::time::toTotalSeconds(stepStartClock);
    for (auto& site : persistence.persistentModifiedSites) {
        appendCommittedSimulationEvent(
            site.pendingOrbitalWarpEvents,
            CommittedSimulationEvent{stepStartElapsedSeconds, stepDeltaSeconds, true, stepStartClock}
        );
    }
}

void archiveCommittedEventsAndOrbitalWarpForPersistentSites(
    SurfaceRegionPersistenceState& persistence
) {
    if (persistence.persistentModifiedSites.empty()) {
        return;
    }
    const std::uint64_t committedCount = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    for (auto& site : persistence.persistentModifiedSites) {
        const std::uint64_t archivedBaseOffset = computeCommittedSimulationEventCount(site.archivedPreWarpEvents);
        const std::uint64_t effectiveStartIndex = std::clamp(
            site.creationEventIndex,
            persistence.committedSimulationEvents.retainedStartEventIndex,
            committedCount
        );
        if (site.hasEvolvedSnapshot && site.evolvedArchivedEventCursor == archivedBaseOffset) {
            const std::uint64_t consumedInCurrentEpoch =
                (site.evolvedEventIndex >= effectiveStartIndex)
                    ? (site.evolvedEventIndex - effectiveStartIndex)
                    : 0ULL;
            site.evolvedArchivedEventCursor = archivedBaseOffset + consumedInCurrentEpoch;
        }
        for (auto& modification : site.modifications) {
            if (modification.appliedOrbitalMacroEpoch != kArchivedTimelineModificationEpochSentinel) {
                const std::uint64_t relativeIndex =
                    (modification.appliedEventIndex >= effectiveStartIndex)
                        ? (modification.appliedEventIndex - effectiveStartIndex)
                        : 0ULL;
                modification.appliedEventIndex = archivedBaseOffset + relativeIndex;
                modification.appliedShiftCount = 0U;
                modification.appliedOrbitalMacroEpoch = kArchivedTimelineModificationEpochSentinel;
            }
        }
        appendCommittedSimulationEventLedgerSlice(
            site.archivedPreWarpEvents,
            persistence.committedSimulationEvents,
            effectiveStartIndex,
            committedCount
        );
        appendCommittedSimulationEventLedgerSlice(
            site.archivedPreWarpEvents,
            site.pendingOrbitalWarpEvents,
            0ULL,
            computeCommittedSimulationEventCount(site.pendingOrbitalWarpEvents)
        );
        clearCommittedSimulationEventLedger(site.pendingOrbitalWarpEvents, true);
        site.creationEventIndex = 0ULL;
        site.evolvedEventIndex = 0ULL;
        site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
        site.materializedModificationCountPerDomain.fill(0U);
    }
}

} // namespace derivean::render::simulation
