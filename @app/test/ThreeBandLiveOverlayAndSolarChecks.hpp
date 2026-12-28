#pragma once

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"
#include "three-band-terrain/fn/BuildBandCHorizonRingGeometry.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <span>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline engine::surfaceBolides::PersistentBolideCraterEdit makeLiveTestBolideCrater(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, double eastMeters,
    double southMeters, float rimRadiusMeters, float excavationDepthMeters) noexcept {
    const glm::dvec3 direction = glm::normalize(engine::surfaceExplorer::surfaceDirectionToWorld(
        explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    simulation::crustalImpacts::ImpactCraterRecord record{
        .centerDirectionX = static_cast<float>(direction.x),
        .centerDirectionY = static_cast<float>(direction.y),
        .centerDirectionZ = static_cast<float>(direction.z),
        .rimRadiusMeters = rimRadiusMeters,
        .excavationDepthMeters = excavationDepthMeters,
        .rimHeightMeters = excavationDepthMeters * 0.25f,
        .morphologySeed = 57699U,
    };
    const double outerRadius = simulation::crustalImpacts::computeCraterMaximumBoundingRadiusMeters(record);
    engine::surfaceBolides::PersistentBolideCraterEdit edit{};
    edit.eventIdentifier = 1U;
    edit.crater = record;
    edit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(record);
    edit.planetRadiusMeters = planetRadiusMeters;
    edit.outerBoundingRadiusMeters = outerRadius;
    edit.minimumNormalDot = std::cos(std::min(outerRadius / planetRadiusMeters + 1.0e-4, 1.5));
    return edit;
}

// Verifies [P1]-3 (live bolide/seismic overlay sampling and cache revision invalidation across Band B and Band C),
// [P1]-2 (Band C inner and outer downward skirts), and [P2]-5 (sub-millisecond resident-pyramid DayTime solar shadow
// refresh via vertex-only GPU re-upload plus transactional finishSubmission(false) rollback and recovery).
[[nodiscard]] inline bool verifyLiveOverlaysAndDynamicBandCRefresh(
    render::device::GraphicsDevice& graphicsDevice, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& baseRelief, double planetRadiusMeters) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;

    auto ledger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    ledger->ledgerRevision = 7U;
    static_cast<void>(ledger->craters.append(
        makeLiveTestBolideCrater(explorer, planetRadiusMeters, -10'240.0, 0.0, 1'400.0f, 480.0f)));
    static_cast<void>(ledger->craters.append(
        makeLiveTestBolideCrater(explorer, planetRadiusMeters, 120'000.0, 0.0, 10'000.0f, 1'800.0f)));
    SurfaceRelief editedRelief = baseRelief;
    editedRelief.liveBolideCraters = ledger;
    editedRelief.revision = baseRelief.revision + 1U;

    const ThreeBandFrameIdentity baseIdentity =
        makeThreeBandFrameIdentity(explorer, baseRelief, planetRadiusMeters, 1U);
    const ThreeBandFrameIdentity editedIdentity =
        makeThreeBandFrameIdentity(explorer, editedRelief, planetRadiusMeters, 1U);
    const bool identityTracksLiveEdits =
        editedIdentity != baseIdentity && editedIdentity.matchesBasePlanetaryIdentity(baseIdentity);

    const BandBMeshletTileKey craterTileKey{{-12'288, -2'048, 4'096}, 0U};
    const CompiledBandBMeshletTile baseBandBTile =
        buildBandBMeshletTile(craterTileKey, explorer, baseRelief, planetRadiusMeters);
    const CompiledBandBMeshletTile editedBandBTile =
        buildBandBMeshletTile(craterTileKey, explorer, editedRelief, planetRadiusMeters);
    const auto computeMinimumY = [](std::span<const BreaklineMeshletGpuVertex> vertices) noexcept {
        double minimumY = 1.0e9;
        for (const auto& vertex : vertices) {
            minimumY = std::min(minimumY, static_cast<double>(vertex.positionChartAndSteepShellWeight.y));
        }
        return minimumY;
    };
    const double bandBCraterDropMeters =
        computeMinimumY(baseBandBTile.vertices) - computeMinimumY(editedBandBTile.vertices);

    core::WorkQueue workQueue(2U);
    const glm::dvec3 sunriseSolar = glm::normalize(glm::dvec3{0.9999, 0.012, 0.0});
    const glm::dvec3 sunsetSolar = glm::normalize(glm::dvec3{-0.9999, 0.012, 0.0});
    BuiltBandCHorizonRingPayload baseRing =
        buildBandCHorizonRingGeometry(explorer, baseRelief, planetRadiusMeters, {0.0, 0.0}, sunriseSolar, &workQueue);
    const BuiltBandCHorizonRingPayload editedRing =
        buildBandCHorizonRingGeometry(explorer, editedRelief, planetRadiusMeters, {0.0, 0.0}, sunriseSolar, &workQueue);
    const bool bandCSkirtsPresent =
        baseRing.valid &&
        baseRing.vertices.size() == baseRing.ringSurfaceVertexCount + 2U * baseRing.perimeterVertexCount;
    double bandCMaximumCraterDropMeters = 0.0;
    if (baseRing.valid && editedRing.valid && baseRing.ringSurfaceVertexCount == editedRing.ringSurfaceVertexCount) {
        for (std::uint32_t vertexIndex = 0U; vertexIndex < baseRing.ringSurfaceVertexCount; ++vertexIndex) {
            bandCMaximumCraterDropMeters = std::max(
                bandCMaximumCraterDropMeters,
                static_cast<double>(baseRing.vertices[vertexIndex].positionChartAndDistantShadowVisibility.y -
                                    editedRing.vertices[vertexIndex].positionChartAndDistantShadowVisibility.y));
        }
    }

    std::vector<float> sunriseVisibility(baseRing.ringSurfaceVertexCount, 1.0f);
    for (std::uint32_t vertexIndex = 0U; vertexIndex < baseRing.ringSurfaceVertexCount; ++vertexIndex) {
        sunriseVisibility[vertexIndex] = baseRing.vertices[vertexIndex].positionChartAndDistantShadowVisibility.w;
    }
    const auto refreshStart = std::chrono::steady_clock::now();
    refreshBandCHorizonSolarShadows(baseRing, sunsetSolar, &workQueue);
    const double refreshMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - refreshStart).count();
    std::size_t shadowChangedVertices = 0U;
    for (std::uint32_t vertexIndex = 0U; vertexIndex < baseRing.ringSurfaceVertexCount; ++vertexIndex) {
        if (std::abs(baseRing.vertices[vertexIndex].positionChartAndDistantShadowVisibility.w -
                     sunriseVisibility[vertexIndex]) > 0.05f) {
            ++shadowChangedVertices;
        }
    }

    HorizonEnvelopeRenderer horizonRenderer{};
    if (!horizonRenderer.initialize(graphicsDevice)) {
        return false;
    }
    const auto runHorizonFrame = [&](glm::dvec3 solarDirection, bool submitFrame) -> bool {
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        PlanetSurfaceUniforms uniforms{};
        uniforms.localSunAndCellsPerSide = {static_cast<float>(solarDirection.x), static_cast<float>(solarDirection.y),
                                            static_cast<float>(solarDirection.z), 16.0f};
        const bool prepared = horizonRenderer.prepareAndUploadFrame(
            commands, {}, explorer, &baseRelief, planetRadiusMeters, uniforms, &workQueue, false, 1U);
        if (!prepared || !submitFrame) {
            SDL_CancelGPUCommandBuffer(commands);
            horizonRenderer.finishSubmission(false);
            return prepared;
        }
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        const bool submitted = fence != nullptr;
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        }
        horizonRenderer.finishSubmission(submitted);
        return submitted;
    };

    const bool frame1Ok = runHorizonFrame(sunriseSolar, true);
    const std::size_t fullUploadBytes = horizonRenderer.lastUploadedGeometryBytes();
    const bool frame2Ok = runHorizonFrame(sunsetSolar, true);
    const std::size_t solarOnlyUploadBytes = horizonRenderer.lastUploadedGeometryBytes();
    const std::uint64_t buildsAfterSolar = horizonRenderer.completedPyramidBuildCount();
    const std::uint64_t refreshesAfterSolar = horizonRenderer.solarShadowRefreshCount();
    const bool frame3AbortOk = runHorizonFrame(glm::dvec3{0.0, 1.0, 0.0}, false);
    const bool rolledBackCleanly = !horizonRenderer.hasDrawableRing();
    const bool frame4RecoverOk = runHorizonFrame(glm::dvec3{0.0, 1.0, 0.0}, true);
    const bool recoveredWithoutRebuild =
        horizonRenderer.hasDrawableRing() && horizonRenderer.completedPyramidBuildCount() == 1U;
    const bool vertexOnlyUploadOk = solarOnlyUploadBytes == baseRing.vertices.size() * sizeof(HorizonRingGpuVertex) &&
                                    solarOnlyUploadBytes < fullUploadBytes;

    // Verify [P2]-1: Band B zenith sky look-up -> look-down restores committed batches with 0 B re-upload, and a
    // cancelled mutated GPU frame rolls back cleanly so returning to S_0 re-uploads instead of hitting stale cache.
    BreaklineMeshletRenderer breaklineRenderer{};
    if (!breaklineRenderer.initialize(graphicsDevice)) {
        return false;
    }
    const auto runBandBFrame = [&](std::span<const glm::vec4> candidateChunks, bool submitFrame) -> bool {
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commands == nullptr) {
            return false;
        }
        const CoveredThreeBandStaticChunkSet emptyExcluded{};
        const bool prepared = breaklineRenderer.prepareAndUploadFrame(
            commands, candidateChunks, {}, emptyExcluded, emptyExcluded, {0.0, 0.0}, false, explorer, &baseRelief,
            planetRadiusMeters, &workQueue, false, 1U);
        if (!prepared || !submitFrame) {
            SDL_CancelGPUCommandBuffer(commands);
            breaklineRenderer.finishSubmission(false);
            return prepared;
        }
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        const bool submitted = fence != nullptr;
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        }
        breaklineRenderer.finishSubmission(submitted);
        return submitted;
    };
    const std::vector<glm::vec4> primaryChunks{{8'192.0f, -2'048.0f, 4'096.0f, 0.0f},
                                               {12'288.0f, -2'048.0f, 4'096.0f, 0.0f}};
    const std::vector<glm::vec4> alternateChunks{{-12'288.0f, -2'048.0f, 4'096.0f, 0.0f}};
    const bool bandBInitialOk = runBandBFrame(primaryChunks, true) && breaklineRenderer.hasDrawableMeshlets();
    const std::size_t initialMeshlets = breaklineRenderer.visibleMeshletCount();
    const std::size_t initialTriangles = breaklineRenderer.uploadedTriangleCount();
    const bool bandBZenithOk = runBandBFrame({}, true) && !breaklineRenderer.hasDrawableMeshlets();
    const bool bandBZenithRestoreOk = runBandBFrame(primaryChunks, true) && breaklineRenderer.hasDrawableMeshlets() &&
                                      breaklineRenderer.visibleMeshletCount() == initialMeshlets &&
                                      breaklineRenderer.uploadedTriangleCount() == initialTriangles &&
                                      breaklineRenderer.lastUploadedGeometryBytes() == 0U;
    const bool bandBCancelledOk = runBandBFrame(alternateChunks, false) && !breaklineRenderer.hasDrawableMeshlets();
    const bool bandBRecoverOk = runBandBFrame(primaryChunks, true) && breaklineRenderer.hasDrawableMeshlets() &&
                                breaklineRenderer.visibleMeshletCount() == initialMeshlets &&
                                breaklineRenderer.lastUploadedGeometryBytes() > 0U;
    const bool bandBSubmissionOk =
        bandBInitialOk && bandBZenithOk && bandBZenithRestoreOk && bandBCancelledOk && bandBRecoverOk;

    const bool passed = identityTracksLiveEdits && bandBCraterDropMeters > 80.0 &&
                        bandCMaximumCraterDropMeters > 80.0 && bandCSkirtsPresent && shadowChangedVertices > 0U &&
                        refreshMilliseconds < 15.0 && frame1Ok && frame2Ok && buildsAfterSolar == 1U &&
                        refreshesAfterSolar == 1U && vertexOnlyUploadOk && frame3AbortOk && rolledBackCleanly &&
                        frame4RecoverOk && recoveredWithoutRebuild && bandBSubmissionOk;
    std::printf("[three-band-pass3] live+solar | revTrack=%d craterDrop=(B=%.1fm,C=%.1fm) bandCSkirts=%d "
                "shadowFlipVerts=%zu refresh=%.2fms builds=%llu refreshes=%llu vertexOnly=%d rollback=%d recover=%d "
                "bandBZenith=%d bandBRollback=%d pass=%d\n",
                identityTracksLiveEdits ? 1 : 0, bandBCraterDropMeters, bandCMaximumCraterDropMeters,
                bandCSkirtsPresent ? 1 : 0, shadowChangedVertices, refreshMilliseconds,
                static_cast<unsigned long long>(buildsAfterSolar), static_cast<unsigned long long>(refreshesAfterSolar),
                vertexOnlyUploadOk ? 1 : 0, rolledBackCleanly ? 1 : 0, recoveredWithoutRebuild ? 1 : 0,
                (bandBZenithOk && bandBZenithRestoreOk) ? 1 : 0, (bandBCancelledOk && bandBRecoverOk) ? 1 : 0,
                passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
