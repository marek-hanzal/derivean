#pragma once

#include "jolt/schema/JoltBodyHandle.hpp"
#include "jolt/service/JoltBodyPool.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-collision-tile/schema/SurfaceCollisionPatch.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/fn/EvaluateLocalFlowCollisionInvalidation.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <Jolt/Physics/Body/BodyCreationSettings.h>
#include <Jolt/Physics/Body/BodyID.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <stdexcept>
#include <utility>

namespace derivean::engine::surfaceExplorer {

struct SurfaceCollisionPatchState {
    SurfaceCollisionPatch patch;
    glm::ivec2 firstTile{};
    const SurfaceRelief* currentRelief = nullptr;
    std::uint64_t currentBaseRevision = 0U;
    std::uint64_t currentRevision = 0U;
    std::uint64_t currentLocalFlowRevision = 0U;
    bool currentLocalFlowAffectsSolidCollision = false;
    std::uint64_t currentLiveBolideLedgerRevision = 0U;
    std::uint64_t currentLiveSeismicLedgerRevision = 0U;
    glm::dvec3 chartUp{};
    glm::dvec3 chartEast{};
    double chartRadiusMeters = 0.0;
    bool valid = false;

    void recordObservedRevisions(const SurfaceRelief* relief, std::uint64_t revision, std::uint64_t localFlowRevision,
                                 bool localFlowAffectsSolidCollision, std::uint64_t bolideLedgerRevision,
                                 std::uint64_t seismicLedgerRevision) noexcept {
        currentRelief = relief;
        currentRevision = revision;
        currentLocalFlowRevision = localFlowRevision;
        currentLocalFlowAffectsSolidCollision = localFlowAffectsSolidCollision;
        currentLiveBolideLedgerRevision = bolideLedgerRevision;
        currentLiveSeismicLedgerRevision = seismicLedgerRevision;
    }
};

inline void refreshSurfaceCollisionPatchBody(SurfaceCollisionPatchState& state, JPH::PhysicsSystem& world,
                                             JPH::TempAllocator& allocator, jolt::JoltBodyPool& bodyPool,
                                             jolt::JoltBodyHandle& terrainBodyHandle,
                                             std::uint64_t& completedTerrainRebuildCount, bool& invalidated,
                                             const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                             double radiusMeters, glm::dvec3 feetMeters) {
    constexpr double tileWidthMeters = smallestSurfaceChunkMeters;
    const glm::dvec2 center{feetMeters.x, feetMeters.z};
    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow)) ? relief->localFlow.get()
                                                                                              : nullptr;
    const surfaceBolides::LiveBolideCraterLedger* activeBolideLedger =
        (relief && relief->liveBolideCraters &&
         surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get()))
            ? relief->liveBolideCraters.get()
            : nullptr;
    const seismicMechanics::LiveSeismicLedger* activeSeismicLedger =
        (relief && relief->liveSeismicEdits &&
         seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get()))
            ? relief->liveSeismicEdits.get()
            : nullptr;
    const auto baseRevision = relief ? relief->baseRevision : 0U;
    const auto revision = relief ? relief->revision : 0U;
    const auto localFlowRevision = activeFlow ? activeFlow->patchRevision : 0U;
    const auto bolideLedgerRevision =
        activeBolideLedger ? std::max<std::uint64_t>(activeBolideLedger->ledgerRevision, 1U) : 0U;
    const auto seismicLedgerRevision =
        activeSeismicLedger ? std::max<std::uint64_t>(activeSeismicLedger->ledgerRevision, 1U) : 0U;
    const bool localFlowAffectsSolidCollision =
        doesLocalSurfaceFlowAffectSolidCollision(explorer, relief, activeFlow, radiusMeters, feetMeters);
    const bool sameFrameAndBase = !invalidated && state.valid && baseRevision == state.currentBaseRevision &&
                                  explorer.up == state.chartUp && explorer.east == state.chartEast &&
                                  radiusMeters == state.chartRadiusMeters &&
                                  ((relief == nullptr) == (state.currentRelief == nullptr));
    const auto minimum = glm::ivec2(glm::floor(center / tileWidthMeters)) - SurfaceCollisionPatch::reach;
    const bool localFlowChanged = (localFlowAffectsSolidCollision || state.currentLocalFlowAffectsSolidCollision) &&
                                  (localFlowRevision != state.currentLocalFlowRevision ||
                                   localFlowAffectsSolidCollision != state.currentLocalFlowAffectsSolidCollision);
    const bool bolideLedgerChanged = bolideLedgerRevision != state.currentLiveBolideLedgerRevision;
    const bool seismicLedgerChanged = seismicLedgerRevision != state.currentLiveSeismicLedgerRevision;
    if (sameFrameAndBase && minimum == state.firstTile && !localFlowChanged && !bolideLedgerChanged &&
        !seismicLedgerChanged) {
        state.recordObservedRevisions(relief, revision, localFlowRevision, localFlowAffectsSolidCollision,
                                      bolideLedgerRevision, seismicLedgerRevision);
        return;
    }

    SurfaceCollisionPatch next;
    constexpr int width = SurfaceCollisionPatch::width;
    bool anyTileRebuilt = !sameFrameAndBase || minimum != state.firstTile;
    std::array<std::array<bool, width>, width> rebuildMask{};
    bool anyDirtyTile = false;
    for (int south = 0; south < width; ++south) {
        for (int east = 0; east < width; ++east) {
            const auto coordinates = minimum + glm::ivec2{east, south};
            const auto previous = coordinates - state.firstTile;
            auto& tile = next.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)];
            const bool inPreviousWindow =
                sameFrameAndBase && previous.x >= 0 && previous.x < width && previous.y >= 0 && previous.y < width;
            const glm::dvec2 tileMinimumMeters = glm::dvec2(coordinates) * tileWidthMeters - 0.25;
            const glm::dvec2 tileMaximumMeters = glm::dvec2(coordinates + glm::ivec2{1, 1}) * tileWidthMeters + 0.25;
            const bool tileTouchedByFlowChange =
                localFlowChanged && (activeFlow == nullptr || !localFlowAffectsSolidCollision ||
                                     chartBoundsOverlapLocalSurfaceFlow(*activeFlow, explorer, radiusMeters,
                                                                        tileMinimumMeters, tileMaximumMeters));
            const bool tileTouchedByBolideChange =
                bolideLedgerChanged &&
                (activeBolideLedger == nullptr ||
                 surfaceBolides::chartBoundsOverlapLiveBolideCraters(*activeBolideLedger, explorer, radiusMeters,
                                                                     tileMinimumMeters, tileMaximumMeters));
            const bool tileTouchedBySeismicChange =
                seismicLedgerChanged &&
                (activeSeismicLedger == nullptr ||
                 seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*activeSeismicLedger, explorer, radiusMeters,
                                                                      tileMinimumMeters, tileMaximumMeters));
            if (inPreviousWindow && !tileTouchedByFlowChange && !tileTouchedByBolideChange &&
                !tileTouchedBySeismicChange) {
                tile = state.patch.tiles[static_cast<std::size_t>(previous.y)][static_cast<std::size_t>(previous.x)];
            } else {
                rebuildMask[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)] = true;
                anyDirtyTile = true;
                anyTileRebuilt = true;
            }
        }
    }

    if (anyDirtyTile) {
        auto& patchRegionalCraters = acquireThreadLocalRegionalImpactCraterSet();
        patchRegionalCraters.valid = false;
        SingleDelaunayTriangleRegion patchSingleTriangle{};
        if (relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
            const glm::dvec2 patchMinimumMeters = glm::dvec2(minimum) * tileWidthMeters - 0.5;
            const glm::dvec2 patchMaximumMeters =
                glm::dvec2(minimum + glm::ivec2{width, width}) * tileWidthMeters + 0.5;
            prepareChartRegionImpactCraters(*relief->planetaryCells, explorer, radiusMeters, patchMinimumMeters,
                                            patchMaximumMeters, patchRegionalCraters, nullptr, &patchSingleTriangle);
        }
        SurfaceRelief strippedWaterFlowRelief{};
        const SurfaceRelief* collisionRelief = relief;
        if (relief != nullptr && activeFlow != nullptr && activeFlow->fluidKind == SurfaceFlowFluidKind::Water &&
            !localFlowAffectsSolidCollision) {
            strippedWaterFlowRelief = *relief;
            strippedWaterFlowRelief.localFlow.reset();
            collisionRelief = &strippedWaterFlowRelief;
        }
        rebuildSurfaceCollisionPatchTiles(explorer, collisionRelief, radiusMeters, minimum, rebuildMask, next,
                                          patchRegionalCraters.valid ? &patchRegionalCraters : nullptr,
                                          patchSingleTriangle.valid ? &patchSingleTriangle : nullptr);
    }

    if (!anyTileRebuilt) {
        state.recordObservedRevisions(relief, revision, localFlowRevision, localFlowAffectsSolidCollision,
                                      bolideLedgerRevision, seismicLedgerRevision);
        return;
    }

    const auto shape = buildSurfaceCollisionPatch(next, allocator);
    const JPH::BodyCreationSettings settings(shape, {minimum.x * tileWidthMeters, 0.0, minimum.y * tileWidthMeters},
                                             JPH::Quat::sIdentity(), JPH::EMotionType::Static, 0);
    const jolt::JoltBodyHandle nextBodyHandle =
        bodyPool.createAndAddBody(world, settings, JPH::EActivation::DontActivate);
    if (!nextBodyHandle.isValid()) {
        throw std::runtime_error("Jolt surface collision body capacity exhausted");
    }
    static_cast<void>(bodyPool.destroyBody(world, terrainBodyHandle));
    terrainBodyHandle = nextBodyHandle;
    state.patch = std::move(next);
    state.firstTile = minimum;
    state.currentBaseRevision = baseRevision;
    state.recordObservedRevisions(relief, revision, localFlowRevision, localFlowAffectsSolidCollision,
                                  bolideLedgerRevision, seismicLedgerRevision);
    state.chartUp = explorer.up;
    state.chartEast = explorer.east;
    state.chartRadiusMeters = radiusMeters;
    state.valid = true;
    invalidated = false;
    ++completedTerrainRebuildCount;
    world.OptimizeBroadPhase();
}

} // namespace derivean::engine::surfaceExplorer
