// Cohesive LRU cache, orbital macro-epoch invalidation, epoch-deduplicated vertex snapshot compaction, and transactional GPU-initialized landing transitions (817 lines).
#include "simulation/fn/SurfaceRegionPersistence.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::render::simulation {

namespace {

constexpr std::size_t kMaximumCachedSurfaceRegions = 4U;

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

void upsertVisitedRegionHistory(
    SurfaceRegionPersistenceState& persistence,
    const VisitedSurfaceRegionHistory& history,
    double planetRadiusMeters
) {
    for (VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                history.currentAnchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            existing = history;
            return;
        }
    }
    persistence.visitedRegionHistories.push_back(history);
}

const VisitedSurfaceRegionHistory* findVisitedRegionHistory(
    const SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& anchor,
    double planetRadiusMeters
) noexcept {
    for (const VisitedSurfaceRegionHistory& existing : persistence.visitedRegionHistories) {
        if (computeGreatCircleDistanceMeters(
                existing.currentAnchor.anchorDirection,
                anchor.anchorDirection,
                planetRadiusMeters
            ) < 1.0) {
            return &existing;
        }
    }
    return nullptr;
}

void saveDepartingRegionToCache(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::world::SurfaceLandingTransition& transition,
    std::uint64_t executedStepCount
) {
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    persistence.activeRegionHistory.currentAnchor = transition.previousAnchor;
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    std::vector<engine::gpu::GpuSurfaceCellState> departingSnapshot;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departingLedger{};
    SurfaceAnchorInteriorColumn departingInteriorColumn{};
    if (!downloadActiveSurfaceAndLedger(resources, departingSnapshot, departingLedger, departingInteriorColumn)) {
        return;
    }

    auto existingDeparting = std::find_if(
        persistence.surfaceRegionCache.begin(),
        persistence.surfaceRegionCache.end(),
        [&](const CachedSurfaceRegion& entry) {
            return computeGreatCircleDistanceMeters(
                       entry.surfaceAnchor.anchorDirection,
                       transition.previousAnchor.anchorDirection,
                       planetRadius
                   ) < 1.0;
        }
    );
    if (existingDeparting != persistence.surfaceRegionCache.end()) {
        existingDeparting->surfaceAnchor = transition.previousAnchor;
        existingDeparting->savedCompletedStepCount = executedStepCount;
        existingDeparting->savedElapsedTimeSeconds = worldState.elapsedSimulationSeconds;
        existingDeparting->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
        existingDeparting->domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
        existingDeparting->domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
        existingDeparting->boundaryLedger = departingLedger;
        existingDeparting->interiorColumn = departingInteriorColumn;
        existingDeparting->surfaceCellStates = std::move(departingSnapshot);
        return;
    }

    if (persistence.surfaceRegionCache.size() >= kMaximumCachedSurfaceRegions) {
        auto oldestEvictable = persistence.surfaceRegionCache.end();
        for (auto iterator = persistence.surfaceRegionCache.begin();
             iterator != persistence.surfaceRegionCache.end();
             ++iterator) {
            const bool isProtectedTarget = computeGreatCircleDistanceMeters(
                                               iterator->surfaceAnchor.anchorDirection,
                                               transition.targetAnchor.anchorDirection,
                                               planetRadius
                                           ) < 1.0;
            if (isProtectedTarget) {
                continue;
            }
            if (oldestEvictable == persistence.surfaceRegionCache.end() ||
                iterator->lastUsedSequenceNumber < oldestEvictable->lastUsedSequenceNumber) {
                oldestEvictable = iterator;
            }
        }
        if (oldestEvictable != persistence.surfaceRegionCache.end()) {
            persistence.surfaceRegionCache.erase(oldestEvictable);
        }
    }

    persistence.surfaceRegionCache.push_back(CachedSurfaceRegion{
        transition.previousAnchor,
        executedStepCount,
        worldState.elapsedSimulationSeconds,
        ++persistence.cacheAccessSequenceCounter,
        resources.domainShiftRemainderEastMeters,
        resources.domainShiftRemainderNorthMeters,
        departingLedger,
        departingInteriorColumn,
        std::move(departingSnapshot),
    });
}

} // namespace

SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept {
    // Sample the same continuous barycentric planetary field used for surface temperature/enthalpy
    // so crossing an SCVT Voronoi boundary never creates a discontinuous geothermal cliff (#93).
    const auto continuousSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        anchor.anchorDirection
    );
    const double columnDepthMeters = std::max(continuousSample.fluidDepthMeters, 1.0e-3);
    const double depthEnthalpy = columnDepthMeters * continuousSample.specificEnthalpyEquivalentKelvin;
    const float depthEnthalpyHigh = static_cast<float>(depthEnthalpy);
    const float depthEnthalpyLow = static_cast<float>(depthEnthalpy - static_cast<double>(depthEnthalpyHigh));
    const float mantleDeltaHigh = static_cast<float>(continuousSample.mantleTemperatureDeltaKelvin);
    const float mantleDeltaLow =
        static_cast<float>(continuousSample.mantleTemperatureDeltaKelvin - static_cast<double>(mantleDeltaHigh));

    const auto primaryMaterial = worldState.currentPlanetState.primaryFluidMaterial;
    const auto equilibrium = derivean::simulation::material::equilibratePhaseFromEnthalpy(
        continuousSample.specificEnthalpyEquivalentKelvin,
        primaryMaterial
    );
    const float thermoSlot =
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(primaryMaterial));
    const float currentSlot =
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(equilibrium.effectiveMaterialIdentifier));

    return SurfaceAnchorInteriorColumn{
        depthEnthalpyHigh,
        depthEnthalpyLow,
        static_cast<float>(columnDepthMeters),
        thermoSlot,
        mantleDeltaHigh,
        mantleDeltaLow,
        static_cast<float>(continuousSample.crustThicknessMeters),
        currentSlot,
    };
}

std::uint64_t resolveCurrentPlanetSnapshotEpoch(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState
) noexcept {
    if (persistence.activePlanetSnapshotEpoch == 0ULL ||
        worldState.currentPlanetState.completedStepCount != persistence.lastCapturedPlanetCompletedStepCount ||
        std::abs(worldState.lastSyncedPlanetTimeSeconds - persistence.lastCapturedPlanetSyncedTimeSeconds) > 1.0e-12) {
        persistence.activePlanetSnapshotEpoch += 1ULL;
        persistence.lastCapturedPlanetCompletedStepCount = worldState.currentPlanetState.completedStepCount;
        persistence.lastCapturedPlanetSyncedTimeSeconds = worldState.lastSyncedPlanetTimeSeconds;
    }
    return persistence.activePlanetSnapshotEpoch;
}

std::size_t computeRetainedShiftHistoryBytes(const SurfaceRegionPersistenceState& persistence) noexcept {
    std::size_t totalBytes = persistence.activeRegionHistory.appliedShifts.size() * sizeof(RecordedSurfaceShift);
    for (const VisitedSurfaceRegionHistory& history : persistence.visitedRegionHistories) {
        totalBytes += history.appliedShifts.size() * sizeof(RecordedSurfaceShift);
    }
    totalBytes += persistence.replayState.replayShifts.size() * sizeof(RecordedSurfaceShift);
    totalBytes += persistence.recordedPlanetCellSnapshots.size() *
        (sizeof(std::uint64_t) + sizeof(engine::gpu::CompactPlanetCellSnapshot));
    return totalBytes;
}

void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline
) {
    if (clearCommittedTimeline) {
        persistence.committedSimulationEvents.clear();
    }
    persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    persistence.surfaceRegionCache.clear();
    persistence.visitedRegionHistories.clear();
    persistence.replayState = PendingSurfaceReplayState{};
    persistence.recordedPlanetCellSnapshots.clear();
    persistence.activePlanetSnapshotEpoch = 0ULL;
    persistence.lastCapturedPlanetCompletedStepCount = 0ULL;
    persistence.lastCapturedPlanetSyncedTimeSeconds = -1.0;

    const std::uint64_t snapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch initialSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            worldState.surfaceAnchor,
            snapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const SurfaceAnchorInteriorColumn initialInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        worldState.surfaceAnchor,
        worldState.surfaceAnchor,
        static_cast<std::uint64_t>(persistence.committedSimulationEvents.size()),
        worldState.elapsedSimulationSeconds,
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        initialInteriorColumn,
        snapshotEpoch,
        initialSpatialPatch.hasSpatialSamples,
        {},
        {},
        {},
    };
    persistence.visitedRegionHistories.push_back(persistence.activeRegionHistory);
}

void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn,
    bool updatesInteriorColumn,
    std::uint64_t planetSnapshotEpoch,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    bool hasSpatialPatch,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderEastMeters,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderNorthMeters
) {
    persistence.activeRegionHistory.currentAnchor = updatedAnchor;
    persistence.activeRegionHistory.appliedShifts.push_back(RecordedSurfaceShift{
        static_cast<std::uint64_t>(persistence.committedSimulationEvents.size()),
        shiftDeltaEastMeters,
        shiftDeltaNorthMeters,
        planetFallbackState,
        planetFallbackSpecificEnthalpyEquivalentKelvin,
        planetThermalColumnDepthMeters,
        updatedAnchor,
        targetInteriorColumn,
        planetSnapshotEpoch,
        primaryFluidMaterial,
        postShiftRemainderEastMeters,
        postShiftRemainderNorthMeters,
        updatesInteriorColumn,
        hasSpatialPatch,
    });

    // Exact same-epoch full-domain eviction compaction (#107): when pure kinematic travel (zero
    // interleaved simulation events) shifts every cell of D3 -> D2 -> D1 -> D0 completely off the
    // grid, rebasing creationAnchor onto the evicted prefix preserves bit-identical replay while
    // keeping long-distance Fly shift history O(1) bounded in memory.
    auto& shifts = persistence.activeRegionHistory.appliedShifts;
    if (!persistence.replayState.isActive &&
        shifts.size() >= 64U &&
        shifts.back().eventIndex == persistence.activeRegionHistory.creationEventIndex) {
        auto suffixEvictsAllInitialDomains = [&](std::size_t startIndex) noexcept -> bool {
            std::array<double, engine::gpu::gpuSurfaceDomainCount> remE =
                shifts[startIndex - 1U].postShiftRemainderEastMeters;
            std::array<double, engine::gpu::gpuSurfaceDomainCount> remN =
                shifts[startIndex - 1U].postShiftRemainderNorthMeters;
            std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMinE{0, 0, 0, 0};
            std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMaxE{511, 511, 511, 511};
            std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMinN{0, 0, 0, 0};
            std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> aliveMaxN{511, 511, 511, 511};
            std::array<bool, engine::gpu::gpuSurfaceDomainCount> domainClean{false, false, false, false};

            for (std::size_t j = startIndex; j < shifts.size(); ++j) {
                const double dE = shifts[j].deltaEastMeters;
                const double dN = shifts[j].deltaNorthMeters;
                std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> colE{};
                std::array<std::int32_t, engine::gpu::gpuSurfaceDomainCount> colN{};
                for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
                    remE[d] += dE;
                    remN[d] += dN;
                    const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
                    colE[d] = static_cast<std::int32_t>(std::llround(remE[d] / spacing));
                    colN[d] = static_cast<std::int32_t>(std::llround(remN[d] / spacing));
                    remE[d] -= static_cast<double>(colE[d]) * spacing;
                    remN[d] -= static_cast<double>(colN[d]) * spacing;
                }
                for (int d = static_cast<int>(engine::gpu::gpuSurfaceDomainCount) - 1; d >= 0; --d) {
                    const bool parentClean =
                        (d == static_cast<int>(engine::gpu::gpuSurfaceDomainCount) - 1) || domainClean[static_cast<std::size_t>(d + 1)];
                    if (!parentClean || domainClean[static_cast<std::size_t>(d)]) {
                        continue;
                    }
                    const std::size_t idx = static_cast<std::size_t>(d);
                    aliveMinE[idx] = std::max<std::int32_t>(0, aliveMinE[idx] - colE[idx]);
                    aliveMaxE[idx] = std::min<std::int32_t>(511, aliveMaxE[idx] - colE[idx]);
                    aliveMinN[idx] = std::max<std::int32_t>(0, aliveMinN[idx] - colN[idx]);
                    aliveMaxN[idx] = std::min<std::int32_t>(511, aliveMaxN[idx] - colN[idx]);
                    if (aliveMinE[idx] > aliveMaxE[idx] || aliveMinN[idx] > aliveMaxN[idx]) {
                        domainClean[idx] = true;
                    }
                }
                if (domainClean[0] && domainClean[1] && domainClean[2] && domainClean[3]) {
                    return true;
                }
            }
            return domainClean[0] && domainClean[1] && domainClean[2] && domainClean[3];
        };

        if (suffixEvictsAllInitialDomains(1U)) {
            std::size_t lo = 1U;
            std::size_t hi = shifts.size() - 1U;
            while (lo < hi) {
                const std::size_t mid = lo + (hi - lo + 1U) / 2U;
                if (suffixEvictsAllInitialDomains(mid)) {
                    lo = mid;
                } else {
                    hi = mid - 1U;
                }
            }
            const RecordedSurfaceShift& rebaseShift = shifts[lo - 1U];
            persistence.activeRegionHistory.creationAnchor = rebaseShift.targetAnchor;
            persistence.activeRegionHistory.creationAnchorSpecificEnthalpyEquivalentKelvin =
                rebaseShift.planetFallbackSpecificEnthalpyEquivalentKelvin;
            persistence.activeRegionHistory.creationThermalColumnDepthMeters =
                rebaseShift.planetThermalColumnDepthMeters;
            persistence.activeRegionHistory.creationPrimaryMaterial = rebaseShift.primaryFluidMaterial;
            if (rebaseShift.updatesInteriorColumn) {
                persistence.activeRegionHistory.creationInteriorColumn = rebaseShift.targetInteriorColumn;
            }
            persistence.activeRegionHistory.creationPlanetSnapshotEpoch = rebaseShift.planetSnapshotEpoch;
            persistence.activeRegionHistory.hasCreationSpatialPatch = rebaseShift.hasSpatialPatch;
            persistence.activeRegionHistory.creationDomainShiftRemainderEastMeters =
                rebaseShift.postShiftRemainderEastMeters;
            persistence.activeRegionHistory.creationDomainShiftRemainderNorthMeters =
                rebaseShift.postShiftRemainderNorthMeters;
            shifts.erase(shifts.begin(), shifts.begin() + static_cast<std::ptrdiff_t>(lo));
        }
    }
}

void preparePendingSurfaceTransition(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr) {
        return;
    }

    // 1. If orbit-only macro time-warp advanced the planetary epoch, immediately invalidate pre-warp
    //    surface RAM caches and origin histories, while keeping activeSurfaceBufferMacroEpoch distinct
    //    until the GPU active surface buffer is actually rebuilt from the evolved planet (#87).
    if (worldState.orbitalMacroEpoch != persistence.cachedOrbitalMacroEpoch) {
        persistence.surfaceRegionCache.clear();
        persistence.visitedRegionHistories.clear();
        persistence.replayState = PendingSurfaceReplayState{};
        persistence.committedSimulationEvents.clear();
        persistence.recordedPlanetCellSnapshots.clear();
        persistence.activePlanetSnapshotEpoch = 0ULL;
        persistence.lastCapturedPlanetCompletedStepCount = 0ULL;
        persistence.lastCapturedPlanetSyncedTimeSeconds = -1.0;
        persistence.cachedOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    }

    const bool activeSurfaceStale = (worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch);
    if (activeSurfaceStale &&
        !worldState.pendingSurfaceTransition.pendingRegionSwitch &&
        worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels) {
        worldState.pendingSurfaceTransition.previousAnchor = worldState.surfaceAnchor;
        worldState.pendingSurfaceTransition.targetAnchor = worldState.surfaceAnchor;
        worldState.pendingSurfaceTransition.isNearbyFootprintShift = false;
        worldState.pendingSurfaceTransition.nearbyDeltaEastMeters = 0.0;
        worldState.pendingSurfaceTransition.nearbyDeltaNorthMeters = 0.0;
        worldState.pendingSurfaceTransition.pendingRegionSwitch = true;
    }

    if (!worldState.pendingSurfaceTransition.pendingRegionSwitch) {
        return;
    }

    const auto transition = worldState.pendingSurfaceTransition;
    worldState.pendingSurfaceTransition.pendingRegionSwitch = false;
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    const std::uint64_t executedStepCount = static_cast<std::uint64_t>(persistence.committedSimulationEvents.size());

    auto findCached = [&](const engine::voxel::SurfaceAnchor& anchor) {
        return std::find_if(
            persistence.surfaceRegionCache.begin(),
            persistence.surfaceRegionCache.end(),
            [&](const CachedSurfaceRegion& entry) {
                return computeGreatCircleDistanceMeters(
                           entry.surfaceAnchor.anchorDirection,
                           anchor.anchorDirection,
                           planetRadius
                       ) < 1.0;
            }
        );
    };

    if (auto protectedTarget = findCached(transition.targetAnchor);
        protectedTarget != persistence.surfaceRegionCache.end()) {
        protectedTarget->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
    }

    const bool wasReplayActive = persistence.replayState.isActive;
    if (!wasReplayActive && !activeSurfaceStale) {
        saveDepartingRegionToCache(resources, persistence, worldState, transition, executedStepCount);
    }

    // Path A: Hot RAM cache hit. Commit GPU upload before mutating surface anchor, remainders, or replay (#111).
    if (auto cachedTarget = findCached(transition.targetAnchor);
        cachedTarget != persistence.surfaceRegionCache.end()) {
        if (!uploadActiveSurfaceAndLedger(
                resources,
                cachedTarget->surfaceCellStates,
                cachedTarget->boundaryLedger,
                cachedTarget->interiorColumn,
                false
            )) {
            std::fprintf(
                stderr,
                "[render] Path A surface cache upload failed; preserving departing surface and pending transition.\n"
            );
            worldState.pendingSurfaceTransition = transition;
            return;
        }
        persistence.replayState = PendingSurfaceReplayState{};
        cachedTarget->lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
        worldState.surfaceAnchor = cachedTarget->surfaceAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        resources.domainShiftRemainderEastMeters = cachedTarget->domainShiftRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = cachedTarget->domainShiftRemainderNorthMeters;

        if (const VisitedSurfaceRegionHistory* targetHistory =
                findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
            persistence.activeRegionHistory = *targetHistory;
        } else {
            persistence.activeRegionHistory.currentAnchor = cachedTarget->surfaceAnchor;
        }
        queueOrCompleteSurfaceReplay(
            resources,
            persistence,
            worldState,
            cachedTarget->surfaceAnchor,
            cachedTarget->savedCompletedStepCount,
            executedStepCount,
            {}
        );
        return;
    }

    // Path B: Evicted visited region deterministic reconstruction on GPU from compact origin + shift history (#112, #111).
    if (const VisitedSurfaceRegionHistory* evictedHistory =
            findVisitedRegionHistory(persistence, transition.targetAnchor, planetRadius)) {
        engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
        if (evictedHistory->hasCreationSpatialPatch) {
            creationSpatialPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                worldState.planetGrid,
                worldState.planetConfiguration,
                evictedHistory->creationPrimaryMaterial,
                evictedHistory->creationAnchor,
                evictedHistory->creationPlanetSnapshotEpoch,
                persistence.recordedPlanetCellSnapshots
            );
        }
        if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
                resources,
                worldState.planetConfiguration,
                evictedHistory->creationAnchorSpecificEnthalpyEquivalentKelvin,
                evictedHistory->creationPrimaryMaterial,
                evictedHistory->creationAnchor,
                evictedHistory->creationElapsedTimeSeconds,
                evictedHistory->creationThermalColumnDepthMeters,
                creationSpatialPatch.hasSpatialSamples ? &creationSpatialPatch : nullptr,
                evictedHistory->creationInteriorColumn,
                false
            )) {
            std::fprintf(
                stderr,
                "[render] Path B GPU surface domain initialization failed; preserving departing surface and pending transition.\n"
            );
            worldState.pendingSurfaceTransition = transition;
            return;
        }

        persistence.replayState = PendingSurfaceReplayState{};
        persistence.activeRegionHistory = *evictedHistory;
        worldState.surfaceAnchor = evictedHistory->currentAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        resources.domainShiftRemainderEastMeters = evictedHistory->creationDomainShiftRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = evictedHistory->creationDomainShiftRemainderNorthMeters;

        queueOrCompleteSurfaceReplay(
            resources,
            persistence,
            worldState,
            evictedHistory->creationAnchor,
            evictedHistory->creationEventIndex,
            executedStepCount,
            evictedHistory->appliedShifts
        );
        return;
    }

    // Path C: Nearby unvisited landing (< 12 km): coordinate-preserving live GPU shift from departing buffers.
    if (transition.isNearbyFootprintShift && !activeSurfaceStale) {
        if (std::abs(resources.gpuPlanetCommittedElapsedSeconds - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
            worldState.currentPlanetState.completedStepCount != resources.gpuPlanetCommittedStepCount) {
            syncCurrentPlanetStateBlocking(resources, worldState);
        }
        const std::uint64_t nearbySnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            transition.targetAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch nearbySpatialPatch =
            engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                worldState.planetGrid,
                worldState.planetConfiguration,
                worldState.currentPlanetState,
                transition.targetAnchor,
                nearbySnapshotEpoch,
                persistence.recordedPlanetCellSnapshots
            );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(
                derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)
            ),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        const SurfaceAnchorInteriorColumn targetInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, transition.targetAnchor);

        auto expectedPostRemaindersEast = wasReplayActive
            ? (persistence.activeRegionHistory.appliedShifts.empty()
                   ? persistence.activeRegionHistory.creationDomainShiftRemainderEastMeters
                   : persistence.activeRegionHistory.appliedShifts.back().postShiftRemainderEastMeters)
            : resources.domainShiftRemainderEastMeters;
        auto expectedPostRemaindersNorth = wasReplayActive
            ? (persistence.activeRegionHistory.appliedShifts.empty()
                   ? persistence.activeRegionHistory.creationDomainShiftRemainderNorthMeters
                   : persistence.activeRegionHistory.appliedShifts.back().postShiftRemainderNorthMeters)
            : resources.domainShiftRemainderNorthMeters;
        for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
            const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[d]);
            expectedPostRemaindersEast[d] += transition.nearbyDeltaEastMeters;
            expectedPostRemaindersNorth[d] += transition.nearbyDeltaNorthMeters;
            expectedPostRemaindersEast[d] -= std::round(expectedPostRemaindersEast[d] / spacing) * spacing;
            expectedPostRemaindersNorth[d] -= std::round(expectedPostRemaindersNorth[d] / spacing) * spacing;
        }
        const RecordedSurfaceShift nearbyShift{
            executedStepCount,
            transition.nearbyDeltaEastMeters,
            transition.nearbyDeltaNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            transition.targetAnchor,
            targetInteriorColumn,
            nearbySnapshotEpoch,
            worldState.currentPlanetState.primaryFluidMaterial,
            expectedPostRemaindersEast,
            expectedPostRemaindersNorth,
            true,
            nearbySpatialPatch.hasSpatialSamples,
        };

        // If the departing site is still catching up via an active replay (#72, #81), keep that replay running
        // with its historical replayAnchor and schedule this nearby shift at the target epoch.
        if (wasReplayActive) {
            persistence.activeRegionHistory.currentAnchor = transition.targetAnchor;
            persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
            upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);
            persistence.replayState.replayShifts.push_back(nearbyShift);
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            return;
        }

        const engine::gpu::GpuCrustReliefParams nearbyCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, transition.targetAnchor);
        SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (shiftCommandBuffer == nullptr) {
            std::fprintf(
                stderr,
                "[render] Path C failed to acquire GPU command buffer; deferring nearby landing transition.\n"
            );
            worldState.pendingSurfaceTransition = transition;
            return;
        }
        const auto savedRemainderEast = resources.domainShiftRemainderEastMeters;
        const auto savedRemainderNorth = resources.domainShiftRemainderNorthMeters;
        // Continuously track the target anchor's barycentric interior thermal state on GPU across shifts (#93, #112).
        uploadSurfaceAnchorInteriorWithinCommandBuffer(shiftCommandBuffer, resources, targetInteriorColumn);
        dispatchSurfaceShift(
            shiftCommandBuffer,
            resources,
            transition.nearbyDeltaEastMeters,
            transition.nearbyDeltaNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            &nearbySpatialPatch,
            &nearbyCrustRelief
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
        if (fence == nullptr) {
            std::fprintf(
                stderr,
                "[render] Path C GPU shift submission failed; deferring nearby landing transition.\n"
            );
            resources.domainShiftRemainderEastMeters = savedRemainderEast;
            resources.domainShiftRemainderNorthMeters = savedRemainderNorth;
            worldState.pendingSurfaceTransition = transition;
            return;
        }
        SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, fence);

        persistence.activeRegionHistory.currentAnchor = transition.targetAnchor;
        persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
        upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

        const auto arrivalEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            anchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial
        );
        const double arrivalSolidScale =
            1.0 - derivean::simulation::material::computeMobileLiquidFraction(arrivalEq.solidFraction);
        const double arrivalReliefM = (arrivalSolidScale > 0.0)
            ? (arrivalSolidScale * engine::gpu::evaluateSurfaceCrustReliefMeters(
                  nearbyCrustRelief, 0.0, 0.0, worldState.planetConfiguration.planetRadiusMeters
              ))
            : 0.0;
        const float arrivalFootH = static_cast<float>(anchorSample.surfaceElevationOffsetMeters + arrivalReliefM);

        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        resources.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
        resources.latestProbeResult.playerFootSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footEastSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footWestSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footNorthSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footSouthSurfaceHeightMeters = arrivalFootH;
        resources.latestProbeResult.footSolidFraction = static_cast<float>(arrivalEq.solidFraction);
        resources.publishedProbeSequence = resources.nextProbeSequence++;
        worldState.latestSurfaceProbeResult = resources.latestProbeResult;
        worldState.cameraState.surfacePositionMeters.y =
            arrivalFootH + worldState.cameraState.eyeHeightAboveSurfaceMeters;
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = true;
        worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
        return;
    }

    // Path D: Brand-new distant unvisited region initialized directly on GPU from live synced planet state (#112, #111).
    if (std::abs(resources.gpuPlanetCommittedElapsedSeconds - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
        worldState.currentPlanetState.completedStepCount != resources.gpuPlanetCommittedStepCount) {
        syncCurrentPlanetStateBlocking(resources, worldState);
    }
    const std::uint64_t newRegionSnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        transition.targetAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch newSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            transition.targetAnchor,
            newRegionSnapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const SurfaceAnchorInteriorColumn newInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, transition.targetAnchor);
    if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
            resources,
            worldState.planetConfiguration,
            anchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial,
            transition.targetAnchor,
            worldState.elapsedSimulationSeconds,
            anchorSample.fluidDepthMeters,
            newSpatialPatch.hasSpatialSamples ? &newSpatialPatch : nullptr,
            newInteriorColumn,
            false
        )) {
        std::fprintf(
            stderr,
            "[render] Path D GPU surface domain initialization failed; preserving departing surface and pending transition.\n"
        );
        worldState.pendingSurfaceTransition = transition;
        return;
    }

    persistence.replayState = PendingSurfaceReplayState{};
    resources.domainShiftRemainderEastMeters.fill(0.0);
    resources.domainShiftRemainderNorthMeters.fill(0.0);
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        transition.targetAnchor,
        transition.targetAnchor,
        executedStepCount,
        worldState.elapsedSimulationSeconds,
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        newInteriorColumn,
        newRegionSnapshotEpoch,
        newSpatialPatch.hasSpatialSamples,
        {},
        {},
        {},
    };
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.pendingSurfaceTransition.isReplayInProgress = false;
    worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;

    const auto arrivalEq = derivean::simulation::material::equilibratePhaseFromEnthalpy(
        anchorSample.specificEnthalpyEquivalentKelvin,
        worldState.currentPlanetState.primaryFluidMaterial
    );
    const double arrivalSolidScale =
        1.0 - derivean::simulation::material::computeMobileLiquidFraction(arrivalEq.solidFraction);
    const auto arrivalCrustRelief =
        engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, transition.targetAnchor);
    const double arrivalReliefM = (arrivalSolidScale > 0.0)
        ? (arrivalSolidScale * engine::gpu::evaluateSurfaceCrustReliefMeters(
              arrivalCrustRelief, 0.0, 0.0, worldState.planetConfiguration.planetRadiusMeters
          ))
        : 0.0;
    const float actualCenterSurfaceHeight =
        static_cast<float>(anchorSample.surfaceElevationOffsetMeters + arrivalReliefM);
    resources.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
    resources.latestProbeResult.playerFootSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footEastSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footWestSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footNorthSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footSouthSurfaceHeightMeters = actualCenterSurfaceHeight;
    resources.latestProbeResult.footSolidFraction = static_cast<float>(arrivalEq.solidFraction);
    resources.publishedProbeSequence = resources.nextProbeSequence++;
    worldState.latestSurfaceProbeResult = resources.latestProbeResult;
    worldState.cameraState.surfacePositionMeters.y =
        actualCenterSurfaceHeight + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    worldState.playerLocomotion.isGrounded = true;
    worldState.activeViewMode = engine::camera::ViewMode::SurfaceVoxels;
}

} // namespace derivean::render::simulation
