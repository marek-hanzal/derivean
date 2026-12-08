#include "frame/fn/ResolveGpuFrameSubmission.hpp"
#include "LandingMaterializationRollbackTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"

#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

namespace {

namespace renderer = render::simulation;

constexpr float editHeightMeters = 2.0f;

enum class ArrivalFrame {
    Submit,
    Cancel,
    CancelWithProbeFailure,
    CancelWithCompositeFailure,
};

bool dispatchArrivalFrame(
    renderer::GpuSimulationResources& resources,
    renderer::SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    ArrivalFrame arrivalFrame
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#236 acquire frame): %s\n", SDL_GetError());
        return false;
    }

    auto* savedProbePipeline = resources.surfaceProbePipeline;
    auto* savedCompositePipeline = resources.surfaceCompositePersistentSitePipeline;
    if (arrivalFrame == ArrivalFrame::CancelWithProbeFailure) {
        resources.surfaceProbePipeline = nullptr;
    } else if (arrivalFrame == ArrivalFrame::CancelWithCompositeFailure) {
        resources.surfaceCompositePersistentSitePipeline = nullptr;
    }
    renderer::dispatchFrameSimulation(
        commandBuffer, resources, persistence, worldState, 0.0, {0.0f, 20.0f, 0.0f}, {0.0f, -1.0f, 0.0f}, false
    );
    resources.surfaceProbePipeline = savedProbePipeline;
    resources.surfaceCompositePersistentSitePipeline = savedCompositePipeline;

    if (arrivalFrame != ArrivalFrame::Submit) {
        const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer::trackSubmittedFence(resources, persistence, nullptr, false, &worldState);
        return cancelled;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    renderer::trackSubmittedFence(resources, persistence, fence, false, &worldState);
    return fence != nullptr;
}

bool verifyArrivalState(
    renderer::GpuSimulationResources& resources,
    const renderer::SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    bool materialized,
    bool landed,
    const char* stage
) {
    const auto& site = persistence.persistentModifiedSites.front();
    const auto expectedMaterialization = materialized
        ? renderer::PersistentModifiedSurfaceSite::kDomainFullyMaterialized
        : renderer::PersistentModifiedSurfaceSite::kDomainAbsent;
    const bool needsComposite = renderer::doesAnchorNeedPersistentSiteCompositing(
        persistence, worldState, worldState.surfaceAnchor
    );
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
    if (!renderer::downloadActiveSurfaceStates(resources, surfaceStates)) {
        return false;
    }
    constexpr std::uint32_t center = engine::gpu::gpuSurfaceDomainHalfDimension;
    const auto& editedCell = surfaceStates[flatSurfaceIndex(0U, center, center)];
    const auto& outsideCell = surfaceStates[flatSurfaceIndex(0U, center + 40U, center)];
    // The sample lies well inside the flat edit. Allow only projection roundoff at the landing anchor.
    constexpr float heightToleranceMeters = 0.0001f;
    const bool geometryMatches =
        std::abs(editedCell.bedrockElevationMeters - (materialized ? editHeightMeters : 0.0f)) < heightToleranceMeters &&
        outsideCell.bedrockElevationMeters == 0.0f &&
        editedCell.fluidDepthMeters == 0.0f && editedCell.depthTemperatureProduct == 0.0f;
    const bool materializationMatches = site.domainMaterializationState[0] == expectedMaterialization &&
        site.materializedModificationCountPerDomain[0] == (materialized ? 1U : 0U) && needsComposite != materialized;
    const bool landingMatches = worldState.pendingSurfaceTransition.isReplayInProgress != landed &&
        persistence.replayState.isActive != landed && persistence.replayState.awaitingArrivalProbe != landed &&
        worldState.activeViewMode == (landed ? engine::camera::ViewMode::SurfaceVoxels : engine::camera::ViewMode::OrbitalGlobe) &&
        (!landed || (worldState.pendingSurfaceTransition.replayProgressFraction == 1.0 &&
                     worldState.latestSurfaceProbeResult.patchValidFlag > 0.5f &&
                     worldState.latestSurfaceProbeResult.probeAnchorGeneration == worldState.surfaceAnchorGeneration));
    const bool passed = geometryMatches && materializationMatches && landingMatches;
    std::printf(
        "[test-gpu] #236 %s: bedrock=%.5f m state=%u count=%zu needsComposite=%d surfaceView=%d replay=%d (%s)\n",
        stage, editedCell.bedrockElevationMeters, static_cast<unsigned>(site.domainMaterializationState[0]),
        site.materializedModificationCountPerDomain[0], needsComposite,
        worldState.activeViewMode == engine::camera::ViewMode::SurfaceVoxels, persistence.replayState.isActive,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

bool verifyArrivalFrame(
    const render::device::GraphicsDevice& graphicsDevice,
    ArrivalFrame arrivalFrame,
    const char* stage
) {
    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    struct ScopedSimulationResources {
        renderer::GpuSimulationResources state{};
        ~ScopedSimulationResources() {
            renderer::releaseGpuSimulationResources(state);
        }
    } resources;
    if (!renderer::initializeGpuSimulationResources(graphicsDevice, worldState, resources.state)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    renderer::SurfaceRegionPersistenceState persistence{};
    renderer::resetSurfaceRegionPersistence(persistence, worldState, true, &resources.state);

    engine::gpu::GpuSurfaceCellState dryCell{};
    dryCell.fluidDepthMeters = 0.0f;
    dryCell.depthTemperatureProduct = 0.0f;
    dryCell.solidFraction = 1.0f;
    const std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount, dryCell);
    if (!renderer::uploadActiveSurfaceStatesBlocking(resources.state, initialStates)) {
        return false;
    }

    // Seed a completed replay whose one saved edit still needs to be composited on arrival.
    auto& site = persistence.persistentModifiedSites.emplace_back();
    site.canonicalAnchor = worldState.surfaceAnchor;
    site.influenceRadiusMeters = 1.0;
    auto& edit = site.modifications.emplace_back();
    edit.centerUnitDirection = worldState.surfaceAnchor.anchorDirection;
    edit.radiusMeters = 1.0;
    edit.bedrockElevationDeltaMeters = editHeightMeters;
    site.hasEvolvedSnapshot = true;
    site.evolvedModificationCount = site.modifications.size();
    auto raisedCell = dryCell;
    raisedCell.bedrockElevationMeters = editHeightMeters;
    site.evolvedSurfaceCellStates.assign(engine::gpu::gpuSurfaceTotalCellCount, raisedCell);

    persistence.replayState.isActive = true;
    persistence.replayState.awaitingArrivalProbe = true;
    persistence.replayState.replayAnchor = worldState.surfaceAnchor;
    worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    worldState.pendingSurfaceTransition.isReplayInProgress = true;
    worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;

    const bool materializes = arrivalFrame != ArrivalFrame::CancelWithCompositeFailure;
    const bool lands = materializes && arrivalFrame != ArrivalFrame::CancelWithProbeFailure;
    if (!dispatchArrivalFrame(resources.state, persistence, worldState, arrivalFrame)) {
        return false;
    }
    const bool arrivalMatches = verifyArrivalState(resources.state, persistence, worldState, materializes, lands, stage);
    if (lands) {
        return arrivalMatches;
    }
    const bool retryMatches = dispatchArrivalFrame(resources.state, persistence, worldState, ArrivalFrame::Submit) &&
        verifyArrivalState(resources.state, persistence, worldState, true, true, "arrival retry");
    return arrivalMatches && retryMatches;
}

} // namespace

bool verifyLandingMaterializationAcrossFrameRollback(const render::device::GraphicsDevice& graphicsDevice) {
    const bool submitted = verifyArrivalFrame(graphicsDevice, ArrivalFrame::Submit, "submitted frame");
    const bool cancelled = verifyArrivalFrame(graphicsDevice, ArrivalFrame::Cancel, "cancelled frame");
    const bool failedProbe = verifyArrivalFrame(
        graphicsDevice, ArrivalFrame::CancelWithProbeFailure, "cancelled frame with unavailable arrival probe"
    );
    const bool failedComposite = verifyArrivalFrame(
        graphicsDevice, ArrivalFrame::CancelWithCompositeFailure, "cancelled frame with unavailable compositor"
    );
    return submitted && cancelled && failedProbe && failedComposite;
}

} // namespace derivean::application::test
