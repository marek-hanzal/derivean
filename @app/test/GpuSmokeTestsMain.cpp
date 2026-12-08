// Cohesive native GPU test runner and benchmark harness with --fast, --only <suite> filter, and per-suite timings (779 lines).
#include "AblationExperimentDurationContractTests.hpp"
#include "CameraSubmergenceTests.hpp"
#include "CrustAgeOverlayContractTests.hpp"
#include "DepthTargetResizeTests.hpp"
#include "DesktopMapResizeTests.hpp"
#include "DesktopSpaceInputTests.hpp"
#include "FlatMapProjectionContractTests.hpp"
#include "GpuContractTests.hpp"
#include "LandingResetTests.hpp"
#include "HorizonSubdivisionTests.hpp"
#include "HorizonLithologyContractTests.hpp"
#include "HorizonSubmissionTests.hpp"
#include "LandingLithologyTests.hpp"
#include "LandingMaterializationRollbackTests.hpp"
#include "OrbitalGlobePickingTests.hpp"
#include "OrbitalPlayerCompassContractTests.hpp"
#include "OrbitalPlayerMarkerReliefTests.hpp"
#include "ProductionPassPlanContractTests.hpp"
#include "ShiftHistoryRollbackTests.hpp"
#include "SurfaceBedrockEditTests.hpp"
#include "SurfaceEditAnchorTests.hpp"
#include "SurfaceFilmThermalContractTests.hpp"
#include "SurfaceLocalRefluxTests.hpp"
#include "SurfaceInteriorShiftTests.hpp"
#include "SurfaceProbeIntersectionTests.hpp"
#include "SurfaceProbeSamplingTests.hpp"
#include "SurfaceReadbackRetryTests.hpp"
#include "SurfaceShiftDepthTests.hpp"
#include "VoxelShadowCasterTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"
#include "world/service/WorldRenderer.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>

int main(int argumentCount, char** argumentValues) {
    using namespace derivean;
    const char* onlySuite = nullptr;
    bool runFastMode = false;
    for (int i = 1; i < argumentCount; ++i) {
        if (std::strcmp(argumentValues[i], "--fast") == 0) {
            runFastMode = true;
        } else if (std::strcmp(argumentValues[i], "--only") == 0 && i + 1 < argumentCount) {
            onlySuite = argumentValues[++i];
        }
    }

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[test-gpu] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean GPU Test Suite", 640, 360, SDL_WINDOW_HIDDEN);
    if (hiddenWindow == nullptr) {
        std::fprintf(stderr, "[test-gpu] SDL_CreateWindow failed: %s\n", SDL_GetError());
        SDL_Quit();
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(hiddenWindow)) {
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    if (runFastMode || onlySuite != nullptr) {
        bool ok = false;
        const char* suiteName = runFastMode ? "fast" : onlySuite;
        const auto suiteStart = std::chrono::steady_clock::now();
        if (std::strcmp(suiteName, "fast") == 0) {
            ok = application::test::verifyFastPhysicsAndMathContracts(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-current") == 0) {
            ok = application::test::verifyLandingPlanetCurrent(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-lithology") == 0) {
            ok = application::test::verifyLandingLithology(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing") == 0) {
            ok = application::test::verifyLandingPersistenceAndWorldAccounting(graphicsDevice);
        } else if (std::strcmp(suiteName, "same-anchor-landing") == 0) {
            ok = application::test::verifySameAnchorLanding(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-thin-film") == 0) {
            ok = application::test::verifyLandingThinFilm(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-film-thermal") == 0) {
            ok = application::test::verifySurfaceFilmThermalDepth(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-reset") == 0) {
            ok = application::test::verifyResetCancelsLanding(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-warp") == 0) {
            ok = application::test::verifySurfaceControlWaitsForLanding(graphicsDevice) &&
                application::test::verifyLandingCancelsOrbitalWarp(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-materialization") == 0) {
            ok = application::test::verifyLandingMaterializationAcrossFrameRollback(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-replay-warp") == 0) {
            ok = application::test::verifyLandingReplayAcrossOrbitalWarp(graphicsDevice);
        } else if (std::strcmp(suiteName, "landing-readback") == 0) {
            ok = application::test::verifySurfaceReadbackRetry(graphicsDevice);
        } else if (std::strcmp(suiteName, "radiative") == 0) {
            ok = application::test::verifyRadiativeCoolingAndDeepTimeJump(graphicsDevice);
        } else if (std::strcmp(suiteName, "live-phase-optics") == 0) {
            ok = application::test::verifyLivePhaseOptics(graphicsDevice);
        } else if (std::strcmp(suiteName, "hud-clock") == 0) {
            ok = application::test::verifyHudSnapshotClock(graphicsDevice);
        } else if (std::strcmp(suiteName, "hud-frame-timing") == 0) {
            ok = application::test::verifyHudFrameTiming(graphicsDevice);
        } else if (std::strcmp(suiteName, "hud-upload-retry") == 0) {
            ok = application::test::verifyHudUploadRecovery(graphicsDevice);
        } else if (std::strcmp(suiteName, "local-game-clock") == 0) {
            ok = application::test::verifyLocalGameClock(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-shift-depth") == 0) {
            ok = application::test::verifySurfaceShiftDepth(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-interior-shift") == 0) {
            ok = application::test::verifySurfaceInteriorShift(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-ledger-precision") == 0) {
            ok = application::test::verifySurfaceLedgerPrecision(graphicsDevice);
        } else if (std::strcmp(suiteName, "near-surface-motion") == 0) {
            ok = application::test::verifyNearSurfaceMotion(graphicsDevice);
        } else if (std::strcmp(suiteName, "submerged-light") == 0) {
            ok = application::test::verifySubmergedLight(graphicsDevice);
        } else if (std::strcmp(suiteName, "shared-replay-fence") == 0) {
            ok = application::test::verifySharedReplayFenceRetirement(graphicsDevice);
        } else if (std::strcmp(suiteName, "readback") == 0) {
            ok = application::test::verifyAsyncPlanetReadbackSurvival(graphicsDevice);
        } else if (std::strcmp(suiteName, "reflux-momentum") == 0) {
            ok = application::test::verifyRefluxMomentum303(graphicsDevice);
        } else if (std::strcmp(suiteName, "planet-inspection") == 0) {
            ok = application::test::verifyBlockingPlanetInspectionPreservesAsyncSnapshot(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-rollback") == 0) {
            ok = application::test::verifyInPlaceSurfaceRollback(graphicsDevice);
        } else if (std::strcmp(suiteName, "phase") == 0) {
            ok = application::test::verifyPhaseTransitionAndSolidification77(graphicsDevice);
        } else if (std::strcmp(suiteName, "enthalpy") == 0) {
            ok = application::test::verifyEnthalpyHandoffAcrossPhaseBoundaries78(graphicsDevice);
        } else if (std::strcmp(suiteName, "time") == 0) {
            ok = application::test::verifyTimeEngineAndRadiativeContracts80To86(graphicsDevice);
        } else if (std::strcmp(suiteName, "solar") == 0) {
            ok = application::test::verifySolarAstronomyAndCoriolis79(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-seam") == 0) {
            ok = application::test::verifyProbeHorizonSeamUpload(graphicsDevice);
        } else if (std::strcmp(suiteName, "resident-horizon-seam") == 0) {
            ok = application::test::verifyResidentHorizonSeam(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-viscosity") == 0) {
            ok = application::test::verifySurfaceProbeViscosity(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-sampling") == 0) {
            ok = application::test::verifySurfaceProbeSampling(graphicsDevice);
        } else if (std::strcmp(suiteName, "horizon-rates") == 0) {
            ok = application::test::verifyHorizonInspectionRates348(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-frame") == 0) {
            ok = application::test::verifyProbeReadbackAcrossFramePasses(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-map-retry") == 0) {
            ok = application::test::verifyProbeReadbackMapRecovery(graphicsDevice);
        } else if (std::strcmp(suiteName, "seams") == 0) {
            ok = application::test::verifySurfaceSeamsMaterialIdentityAndBoundary88To90(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-local-reflux") == 0) {
            ok = application::test::verifyLocalSurfaceReflux(graphicsDevice);
        } else if (std::strcmp(suiteName, "anchor") == 0) {
            ok = application::test::verifyReplayAnchorAndPostJumpSync81And87(graphicsDevice);
        } else if (std::strcmp(suiteName, "fly-support") == 0) {
            ok = application::test::verifyFlyFootSupportRate228(graphicsDevice);
        } else if (std::strcmp(suiteName, "player") == 0) {
            ok = application::test::verifyPlayerLocomotionAndCollision110(graphicsDevice);
        } else if (std::strcmp(suiteName, "shoreline") == 0) {
            ok = application::test::verifyShorelineLocomotion203(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-column") == 0) {
            ok = application::test::verifySurfaceProbeColumnMeasurements(graphicsDevice);
        } else if (std::strcmp(suiteName, "radiogenic") == 0) {
            ok = application::test::verifyIndependentRadiogenicHeating(graphicsDevice);
        } else if (std::strcmp(suiteName, "interior") == 0) {
            ok = application::test::verifyInteriorThermalEngineAndCrustGrowth93(graphicsDevice);
        } else if (std::strcmp(suiteName, "temperature-rate") == 0) {
            ok = application::test::verifyLiveTemperatureRate(graphicsDevice);
        } else if (std::strcmp(suiteName, "crust-age") == 0) {
            ok = application::test::verifyCrustAgePrecision(graphicsDevice);
        } else if (std::strcmp(suiteName, "crust-age-overlay") == 0) {
            ok = application::test::verifyCrustAgeOverlay(graphicsDevice);
        } else if (std::strcmp(suiteName, "depth-target-resize") == 0) {
            ok = application::test::verifyDepthTargetResize(graphicsDevice);
        } else if (std::strcmp(suiteName, "horizon-submission") == 0) {
            ok = application::test::verifyHorizonSubmissionRecovery(graphicsDevice);
        } else if (std::strcmp(suiteName, "lighting") == 0) {
            ok = application::test::verifySurfaceLightingAndCastShadows(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-fresnel") == 0) {
            ok = application::test::verifySurfaceMaterialFresnel(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-material-grain") == 0) {
            ok = application::test::verifySurfaceMaterialGrain(graphicsDevice);
        } else if (std::strcmp(suiteName, "horizon-subdivision") == 0) {
            ok = application::test::verifyHorizonSubdivisionContinuity(graphicsDevice);
        } else if (std::strcmp(suiteName, "horizon-lithology") == 0) {
            ok = application::test::verifyHorizonLithology(graphicsDevice);
        } else if (std::strcmp(suiteName, "voxel-shadow") == 0) {
            ok = application::test::verifyThinVoxelCasterShadows(graphicsDevice);
        } else if (std::strcmp(suiteName, "camera-submergence") == 0) {
            ok = application::test::verifyCameraSubmergenceOnRenderedTerrain(graphicsDevice);
        } else if (std::strcmp(suiteName, "probe-intersection") == 0) {
            ok = application::test::verifySurfaceProbeIntersections(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-quad-capacity") == 0) {
            ok = application::test::verifySurfaceQuadCapacity(graphicsDevice);
        } else if (std::strcmp(suiteName, "star-sampling") == 0) {
            ok = application::test::verifySiderealStarSampling(graphicsDevice);
        } else if (std::strcmp(suiteName, "submerged-sky") == 0) {
            ok = application::test::verifySubmergedSkyRefraction(graphicsDevice);
        } else if (std::strcmp(suiteName, "sky") == 0) {
            ok = application::test::verifySkyDomeAndPhysicalSun126(graphicsDevice);
        } else if (std::strcmp(suiteName, "orbital-globe-picking") == 0) {
            ok = application::test::verifyOrbitalGlobePicking(graphicsDevice);
        } else if (std::strcmp(suiteName, "marker-relief") == 0) {
            ok = application::test::verifyOrbitalPlayerMarkerOnRenderedRelief(graphicsDevice);
        } else if (std::strcmp(suiteName, "compass-marker") == 0) {
            ok = application::test::verifyOrbitalPlayerCompassMarker(graphicsDevice);
        } else if (std::strcmp(suiteName, "flat-map") == 0) {
            ok = application::test::verifyFlatMapProjection(graphicsDevice);
        } else if (std::strcmp(suiteName, "desktop-map-resize") == 0) {
            ok = application::test::verifyDesktopMapResize(hiddenWindow);
        } else if (std::strcmp(suiteName, "desktop-space-input") == 0) {
            ok = application::test::verifyDesktopSpaceInput(hiddenWindow);
        } else if (std::strcmp(suiteName, "ablation-submission") == 0) {
            ok = application::test::verifyAblationFrameSubmission282(graphicsDevice);
        } else if (std::strcmp(suiteName, "warp") == 0 || std::strcmp(suiteName, "geological") == 0) {
            ok = application::test::verifyGeologicalWarpOverlaysAndAblation97(graphicsDevice);
        } else if (std::strcmp(suiteName, "replay") == 0) {
            ok = application::test::verifyBudgetedReplayFrameTime74(graphicsDevice);
        } else if (std::strcmp(suiteName, "departure-ledger") == 0) {
            ok = application::test::verifyDepartureLedgerSurvivesCancelledShift(graphicsDevice);
        } else if (std::strcmp(suiteName, "shift-history-rollback") == 0) {
            ok = application::test::verifyShiftHistoryFrameRollback(graphicsDevice);
        } else if (std::strcmp(suiteName, "replay-journal") == 0) {
            ok = application::test::verifyReplayJournalFrameRollback(graphicsDevice);
        } else if (std::strcmp(suiteName, "ledger") == 0) {
            ok = application::test::verifyBoundedReplayLedger137(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-bedrock-edit") == 0) {
            ok = application::test::verifySurfaceBedrockEditPreservesWater(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-edit-readback") == 0) {
            ok = application::test::verifySurfaceEditReadbackRetry(graphicsDevice);
        } else if (std::strcmp(suiteName, "surface-edit-anchor") == 0) {
            ok = application::test::verifySurfaceEditUsesCommittedAnchor(graphicsDevice);
        } else if (std::strcmp(suiteName, "site-shoreline") == 0) {
            ok = application::test::verifyPersistentSiteShoreline(graphicsDevice);
        } else if (std::strcmp(suiteName, "route") == 0 || std::strcmp(suiteName, "route113") == 0) {
            ok = application::test::verifyRouteIndependenceAndLocalPersistence113(graphicsDevice);
        } else if (std::strcmp(suiteName, "pass-plan") == 0) {
            ok = application::test::verifyProductionPassPlanContracts136(graphicsDevice);
        } else {
            std::fprintf(stderr, "[test-gpu] unknown --only suite: %s\n", suiteName);
        }
        const double suiteSec =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStart).count();
        std::printf("[test-gpu] suite=%s result=%s elapsed=%.2fs\n", suiteName, ok ? "PASS" : "FAIL", suiteSec);
        graphicsDevice.shutdown();
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return ok ? 0 : 1;
    }

    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.surfacePitchRadians = -0.35f;

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        graphicsDevice.shutdown();
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    render::world::WorldRenderer worldRenderer;
    if (!worldRenderer.initialize(graphicsDevice)) {
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    application::ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 640U, 360U, 1.0f)) {
        worldRenderer.shutdown();
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_DestroyWindow(hiddenWindow);
        SDL_Quit();
        return 1;
    }

    SDL_GPUTextureCreateInfo colorTargetInfo{};
    colorTargetInfo.type = SDL_GPU_TEXTURETYPE_2D;
    colorTargetInfo.format = graphicsDevice.swapchainFormat();
    colorTargetInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorTargetInfo.width = 640U;
    colorTargetInfo.height = 360U;
    colorTargetInfo.layer_count_or_depth = 1U;
    colorTargetInfo.num_levels = 1U;
    colorTargetInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTexture* offscreenColor = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &colorTargetInfo);
    auto* offscreenDepth = graphicsDevice.prepareDepthTarget(640U, 360U);

    const bool renderSucceeded = offscreenColor != nullptr && offscreenDepth != nullptr;
    const double initialLatitude = worldState.surfaceAnchor.latitudeDegrees;

    constexpr int benchmarkFrameCount = 30;
    const engine::camera::CameraRay initialCrosshairRay = engine::camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState,
        engine::camera::ViewMode::SurfaceVoxels,
        640.0f / 360.0f,
        0.5f,
        0.5f
    );
    const auto computeOnlyStart = std::chrono::steady_clock::now();
    for (int frameIndex = 0; frameIndex < benchmarkFrameCount; ++frameIndex) {
        if (frameIndex == 15) {
            for (int walkStep = 0; walkStep < 20; ++walkStep) {
                engine::world::moveSurfaceCameraAndReanchor(worldState, 0.25f, 0.35f, 0.0f);
            }
        }
        const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        const bool capturePlanetDiagnostics = (frameIndex == benchmarkFrameCount - 1);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchFrameSimulation(
            commandBuffer,
            worldState,
            stepDeltaSeconds,
            initialCrosshairRay.origin,
            initialCrosshairRay.directionUnit,
            capturePlanetDiagnostics
        );
        if (capturePlanetDiagnostics) {
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            gpuSimulationEngine.trackSubmittedFence(fence, true);
        } else {
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
    }
    gpuSimulationEngine.pollCompletedReadbacks(worldState, true);
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto computeOnlyEnd = std::chrono::steady_clock::now();
    const double averageGpuComputeMilliseconds =
        std::chrono::duration<double, std::milli>(computeOnlyEnd - computeOnlyStart).count() /
        static_cast<double>(benchmarkFrameCount);

    const glm::mat4 surfaceProjectionMatrix = engine::camera::computeReversedZProjectionMatrix(
        worldState.cameraState.verticalFieldOfViewRadians,
        640.0f / 360.0f,
        0.08f,
        400000.0f
    );
    const glm::mat4 surfaceViewMatrix =
        engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels);
    const glm::vec3 surfaceCameraPosition =
        engine::camera::computeActiveCameraPosition(worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels);
    const auto renderOnlyStart = std::chrono::steady_clock::now();
    for (int frameIndex = 0; frameIndex < benchmarkFrameCount && renderSucceeded; ++frameIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        worldRenderer.drawWorld(
            commandBuffer,
            offscreenColor,
            offscreenDepth,
            {colorTargetInfo.width, colorTargetInfo.height},
            gpuSimulationEngine,
            worldState,
            surfaceProjectionMatrix * surfaceViewMatrix,
            surfaceCameraPosition,
            glm::normalize(glm::vec3{0.4f, 0.85f, 0.35f})
        );
        worldRenderer.resolveHorizonSubmission(commandBuffer, SDL_SubmitGPUCommandBuffer(commandBuffer));
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto renderOnlyEnd = std::chrono::steady_clock::now();
    const double averageGpuRenderMilliseconds =
        std::chrono::duration<double, std::milli>(renderOnlyEnd - renderOnlyStart).count() /
        static_cast<double>(benchmarkFrameCount);

    if (renderSucceeded) {
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
        const engine::world::FrameDiagnosticReport globeReport = engine::world::buildFrameDiagnosticReport(
            worldState,
            gpuSimulationEngine.latestProbeResult(),
            640.0f / 360.0f,
            0.5f,
            0.5f,
            60.0
        );
        diagnosticHud.updateTelemetry(globeReport);

        SDL_GPUCommandBuffer* globeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const glm::mat4 projectionMatrix = engine::camera::computeReversedZProjectionMatrix(
            worldState.cameraState.verticalFieldOfViewRadians,
            640.0f / 360.0f,
            0.08f,
            400000.0f
        );
        const glm::mat4 viewMatrix =
            engine::camera::computeCameraViewMatrix(worldState.cameraState, engine::camera::ViewMode::OrbitalGlobe);
        const glm::vec3 globeCameraPosition =
            engine::camera::computeActiveCameraPosition(worldState.cameraState, engine::camera::ViewMode::OrbitalGlobe);
        worldRenderer.drawWorld(
            globeCommandBuffer,
            offscreenColor,
            offscreenDepth,
            {colorTargetInfo.width, colorTargetInfo.height},
            gpuSimulationEngine,
            worldState,
            projectionMatrix * viewMatrix,
            globeCameraPosition,
            glm::normalize(glm::vec3{0.4f, 0.85f, 0.35f})
        );
        diagnosticHud.renderOverlay(globeCommandBuffer, offscreenColor);
        const bool globeSubmitted = SDL_SubmitGPUCommandBuffer(globeCommandBuffer);
        diagnosticHud.finishFrameSubmission(globeSubmitted);
        worldRenderer.resolveHorizonSubmission(globeCommandBuffer, globeSubmitted);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    if (offscreenColor != nullptr) {
        SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), offscreenColor);
    }
    // Shut down the smoke-test RmlUi context before running independent suites that own their own DiagnosticHud (#97).
    diagnosticHud.shutdown();

    const bool walkMovedOnSphere = std::abs(worldState.surfaceAnchor.latitudeDegrees - initialLatitude) > 1.0e-6;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    const engine::world::FrameDiagnosticReport finalReport = engine::world::buildFrameDiagnosticReport(
        worldState,
        gpuSimulationEngine.latestProbeResult(),
        640.0f / 360.0f,
        0.5f,
        0.5f,
        60.0
    );

    auto runTimedSuite = [](const char* suiteLabel, auto&& suiteFn) -> bool {
        const auto start = std::chrono::steady_clock::now();
        const bool passed = suiteFn();
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::printf("[test-gpu] timing %-22s = %5.2fs (%s)\n", suiteLabel, seconds, passed ? "PASS" : "FAIL");
        return passed;
    };

    const bool couplingContractVerified = runTimedSuite("couplingOverlap73", [&]() {
        return application::test::verifyDeterministicSurfaceCouplingOverlap(graphicsDevice, gpuSimulationEngine);
    });
    const bool landingPersistenceVerified = runTimedSuite("landingPersistence72", [&]() {
        return application::test::verifyLandingPersistenceAndWorldAccounting(graphicsDevice);
    });
    const bool sameAnchorLandingVerified = runTimedSuite("sameAnchorLanding154", [&]() {
        return application::test::verifySameAnchorLanding(graphicsDevice);
    });
    const bool landingPlanetCurrentVerified = runTimedSuite("landingPlanetCurrent233", [&]() {
        return application::test::verifyLandingPlanetCurrent(graphicsDevice);
    });
    const bool landingThinFilmVerified = runTimedSuite("landingThinFilm234", [&]() {
        return application::test::verifyLandingThinFilm(graphicsDevice);
    });
    const bool landingLithologyVerified = runTimedSuite("landingLithology235", [&]() {
        return application::test::verifyLandingLithology(graphicsDevice);
    });
    const bool landingWarpVerified = runTimedSuite("landing181And213And214", [&]() {
        const bool controlsVerified = application::test::verifySurfaceControlWaitsForLanding(graphicsDevice);
        const bool replayVerified = application::test::verifyLandingReplayAcrossOrbitalWarp(graphicsDevice);
        const bool landingVerified = application::test::verifyLandingCancelsOrbitalWarp(graphicsDevice);
        return controlsVerified && replayVerified && landingVerified;
    });
    const bool landingResetVerified = runTimedSuite("landingReset349", [&]() {
        return application::test::verifyResetCancelsLanding(graphicsDevice);
    });
    const bool landingMaterializationVerified = runTimedSuite("landingMaterialization236", [&]() {
        return application::test::verifyLandingMaterializationAcrossFrameRollback(graphicsDevice);
    });
    const bool surfaceReadbackVerified = runTimedSuite("landingReadback156", [&]() {
        return application::test::verifySurfaceReadbackRetry(graphicsDevice);
    });
    const bool depthTargetResizeVerified = runTimedSuite("depthTargetResize296", [&]() {
        return application::test::verifyDepthTargetResize(graphicsDevice);
    });
    const bool horizonSubmissionVerified = runTimedSuite("horizonSubmission270", [&]() {
        return application::test::verifyHorizonSubmissionRecovery(graphicsDevice);
    });
    const bool residentHorizonSeamVerified = runTimedSuite("residentHorizonSeam275", [&]() {
        return application::test::verifyResidentHorizonSeam(graphicsDevice);
    });
    const bool radiativeCoolingVerified = runTimedSuite("radiativeSlice1And76", [&]() {
        return application::test::verifyRadiativeCoolingAndDeepTimeJump(graphicsDevice);
    });
    const bool sharedReplayFenceVerified = runTimedSuite("sharedReplayFence161", [&]() {
        return application::test::verifySharedReplayFenceRetirement(graphicsDevice);
    });
    const bool asyncReadbackVerified = runTimedSuite("asyncReadback75", [&]() {
        return application::test::verifyAsyncPlanetReadbackSurvival(graphicsDevice);
    });
    const bool hudFrameTimingVerified = runTimedSuite("hudFrameTiming297", [&]() {
        return application::test::verifyHudFrameTiming(graphicsDevice);
    });
    const bool hudUploadRecoveryVerified = runTimedSuite("hudUploadRecovery273", [&]() {
        return application::test::verifyHudUploadRecovery(graphicsDevice);
    });
    const bool localGameClockVerified = runTimedSuite("localGameClock240", [&]() {
        return application::test::verifyLocalGameClock(graphicsDevice);
    });
    const bool probeReadbackRetryVerified = runTimedSuite("probeMapRetry239", [&]() {
        return application::test::verifyProbeReadbackMapRecovery(graphicsDevice);
    });
    const bool phaseTransitionVerified = runTimedSuite("phaseTransition77", [&]() {
        return application::test::verifyPhaseTransitionAndSolidification77(graphicsDevice);
    });
    const bool surfaceProbeViscosityVerified = runTimedSuite("surfaceProbeViscosity224", [&]() {
        return application::test::verifySurfaceProbeViscosity(graphicsDevice);
    });
    const bool horizonInspectionRatesVerified = runTimedSuite("horizonInspectionRates348", [&]() {
        return application::test::verifyHorizonInspectionRates348(graphicsDevice);
    });
    const bool enthalpyHandoffVerified = runTimedSuite("enthalpyHandoff78", [&]() {
        return application::test::verifyEnthalpyHandoffAcrossPhaseBoundaries78(graphicsDevice);
    });
    const bool shiftHistoryRollbackVerified = runTimedSuite("shiftHistoryRollback180", [&]() {
        return application::test::verifyShiftHistoryFrameRollback(graphicsDevice);
    });
    const bool replayJournalVerified = runTimedSuite("replayJournal219", [&]() {
        return application::test::verifyReplayJournalFrameRollback(graphicsDevice);
    });
    const bool budgetedReplayVerified = runTimedSuite("budgetedReplay74", [&]() {
        return application::test::verifyBudgetedReplayFrameTime74(graphicsDevice);
    });
    const bool solarAstronomyVerified = runTimedSuite("solarSlice3And79", [&]() {
        return application::test::verifySolarAstronomyAndCoriolis79(graphicsDevice);
    });
    const bool seamsIdentityBoundaryVerified = runTimedSuite("seamsIdBoundary88To90", [&]() {
        return application::test::verifySurfaceSeamsMaterialIdentityAndBoundary88To90(graphicsDevice);
    });
    const bool timeEngineVerified = runTimedSuite("timeEngine80To86", [&]() {
        return application::test::verifyTimeEngineAndRadiativeContracts80To86(graphicsDevice);
    });
    const bool replayAnchorSyncVerified = runTimedSuite("anchorSync81And87", [&]() {
        return application::test::verifyReplayAnchorAndPostJumpSync81And87(graphicsDevice);
    });
    const bool interiorThermalVerified = runTimedSuite("interiorSlice41And93", [&]() {
        return application::test::verifyInteriorThermalEngineAndCrustGrowth93(graphicsDevice);
    });
    const bool liveTemperatureRateVerified = runTimedSuite("temperatureRate158", [&]() {
        return application::test::verifyLiveTemperatureRate(graphicsDevice);
    });
    const bool crustAgeVerified = runTimedSuite("crustAge167", [&]() {
        return application::test::verifyCrustAgePrecision(graphicsDevice);
    });
    const bool flyFootSupportVerified = runTimedSuite("flyFootSupport228", [&]() {
        return application::test::verifyFlyFootSupportRate228(graphicsDevice);
    });
    const bool playerLocomotionVerified = runTimedSuite("playerLocomotion110", [&]() {
        return application::test::verifyPlayerLocomotionAndCollision110(graphicsDevice);
    });
    const bool lightingAndShadowsVerified = runTimedSuite("lightingShadows", [&]() {
        return application::test::verifySurfaceLightingAndCastShadows(graphicsDevice);
    });
    const bool surfaceFresnelVerified = runTimedSuite("surfaceFresnel314", [&]() {
        return application::test::verifySurfaceMaterialFresnel(graphicsDevice);
    });
    const bool surfaceMaterialGrainVerified = runTimedSuite("surfaceMaterialGrain321", [&]() {
        return application::test::verifySurfaceMaterialGrain(graphicsDevice);
    });
    const bool thinVoxelShadowVerified = runTimedSuite("thinVoxelShadow271", [&]() {
        return application::test::verifyThinVoxelCasterShadows(graphicsDevice);
    });
    const bool cameraSubmergenceVerified = runTimedSuite("cameraSubmergence290", [&]() {
        return application::test::verifyCameraSubmergenceOnRenderedTerrain(graphicsDevice);
    });
    const bool surfaceProbeIntersectionsVerified = runTimedSuite("surfaceProbeIntersections345", [&]() {
        return application::test::verifySurfaceProbeIntersections(graphicsDevice);
    });
    const bool surfaceQuadCapacityVerified = runTimedSuite("surfaceQuadCapacity289", [&]() {
        return application::test::verifySurfaceQuadCapacity(graphicsDevice);
    });
    const bool starsVerified = runTimedSuite("siderealStarSampling286", [&]() {
        return application::test::verifySiderealStarSampling(graphicsDevice);
    });
    const bool submergedSkyVerified = runTimedSuite("submergedSky294", [&]() {
        return application::test::verifySubmergedSkyRefraction(graphicsDevice);
    });
    const bool skyAndSunVerified = runTimedSuite("skyAndSun126", [&]() {
        return application::test::verifySkyDomeAndPhysicalSun126(graphicsDevice);
    });
    const bool orbitalGlobePickingVerified = runTimedSuite("orbitalGlobePicking148", [&]() {
        return application::test::verifyOrbitalGlobePicking(graphicsDevice);
    });
    const bool markerReliefVerified = runTimedSuite("markerRelief287", [&]() {
        return application::test::verifyOrbitalPlayerMarkerOnRenderedRelief(graphicsDevice);
    });
    const bool horizonSubdivisionVerified = runTimedSuite("horizonSubdivision292", [&]() {
        return application::test::verifyHorizonSubdivisionContinuity(graphicsDevice);
    });
    const bool compassMarkerVerified = runTimedSuite("compassMarker278", [&]() {
        return application::test::verifyOrbitalPlayerCompassMarker(graphicsDevice);
    });
    const bool flatMapVerified = runTimedSuite("flatMap149", [&]() {
        return application::test::verifyFlatMapProjection(graphicsDevice);
    });
    const bool crustAgeOverlayVerified = runTimedSuite("crustAgeOverlay327", [&]() {
        return application::test::verifyCrustAgeOverlay(graphicsDevice);
    });
    const bool desktopMapResizeVerified = runTimedSuite("desktopMapResize313", [&]() {
        return application::test::verifyDesktopMapResize(hiddenWindow);
    });
    const bool desktopSpaceInputVerified = runTimedSuite("desktopSpaceInput326", [&]() {
        return application::test::verifyDesktopSpaceInput(hiddenWindow);
    });
    const bool geologicalWarpVerified = runTimedSuite("geologicalWarp97", [&]() {
        return application::test::verifyGeologicalWarpOverlaysAndAblation97(graphicsDevice);
    });
    const bool surfaceBedrockEditVerified = runTimedSuite("surfaceBedrockEdit192", [&]() {
        return application::test::verifySurfaceBedrockEditPreservesWater(graphicsDevice);
    });
    const bool surfaceEditReadbackVerified = runTimedSuite("surfaceEditReadback319", [&]() {
        return application::test::verifySurfaceEditReadbackRetry(graphicsDevice);
    });
    const bool surfaceEditAnchorVerified = runTimedSuite("surfaceEditAnchor215", [&]() {
        return application::test::verifySurfaceEditUsesCommittedAnchor(graphicsDevice);
    });
    const bool probeSamplingVerified = runTimedSuite("probeSampling229", [&]() {
        return application::test::verifySurfaceProbeSampling(graphicsDevice);
    });
    const bool surfaceShiftDepthVerified = runTimedSuite("surfaceShiftDepth169", [&]() {
        return application::test::verifySurfaceShiftDepth(graphicsDevice);
    });
    const bool surfaceInteriorShiftVerified = runTimedSuite("surfaceInteriorShift188", [&]() {
        return application::test::verifySurfaceInteriorShift(graphicsDevice);
    });
    const bool surfaceLedgerPrecisionVerified = runTimedSuite("surfaceLedgerPrecision227", [&]() {
        return application::test::verifySurfaceLedgerPrecision(graphicsDevice);
    });
    const bool nearSurfaceMotionVerified = runTimedSuite("nearSurfaceMotion244", [&]() {
        return application::test::verifyNearSurfaceMotion(graphicsDevice);
    });
    const bool submergedLightVerified = runTimedSuite("submergedLight285", [&]() {
        return application::test::verifySubmergedLight(graphicsDevice);
    });
    const bool routeIndependenceVerified = runTimedSuite("routePersistence113", [&]() {
        return application::test::verifyRouteIndependenceAndLocalPersistence113(graphicsDevice);
    });
    const bool departureLedgerVerified = runTimedSuite("departureLedger237", [&]() {
        return application::test::verifyDepartureLedgerSurvivesCancelledShift(graphicsDevice);
    });
    const bool productionPassPlanVerified = runTimedSuite("productionPassPlan136", [&]() {
        return application::test::verifyProductionPassPlanContracts136(graphicsDevice);
    });

    // Measure deep-time radiative jump GPU latency across all 1,089,538 cells (planet + 4 surface domains).
    const auto jumpBenchStart = std::chrono::steady_clock::now();
    constexpr int jumpBenchmarkCount = 30;
    for (int jumpIndex = 0; jumpIndex < jumpBenchmarkCount; ++jumpIndex) {
        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchRadiativeTimeJump(jumpCommandBuffer, worldState, 86400.0);
        SDL_SubmitGPUCommandBuffer(jumpCommandBuffer);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto jumpBenchEnd = std::chrono::steady_clock::now();
    const double averageGpuJumpMilliseconds =
        std::chrono::duration<double, std::milli>(jumpBenchEnd - jumpBenchStart).count() /
        static_cast<double>(jumpBenchmarkCount);

    const bool gpuTestsPassed =
        renderSucceeded &&
        walkMovedOnSphere &&
        couplingContractVerified &&
        landingPersistenceVerified &&
        sameAnchorLandingVerified &&
        landingPlanetCurrentVerified &&
        landingThinFilmVerified &&
        landingLithologyVerified &&
        landingWarpVerified &&
        landingResetVerified &&
        landingMaterializationVerified &&
        surfaceReadbackVerified &&
        depthTargetResizeVerified &&
        horizonSubmissionVerified &&
        residentHorizonSeamVerified &&
        radiativeCoolingVerified &&
        sharedReplayFenceVerified &&
        asyncReadbackVerified &&
        localGameClockVerified &&
        hudFrameTimingVerified &&
        hudUploadRecoveryVerified &&
        probeReadbackRetryVerified &&
        phaseTransitionVerified &&
        surfaceProbeViscosityVerified &&
        horizonInspectionRatesVerified &&
        enthalpyHandoffVerified &&
        shiftHistoryRollbackVerified &&
        replayJournalVerified &&
        budgetedReplayVerified &&
        solarAstronomyVerified &&
        seamsIdentityBoundaryVerified &&
        timeEngineVerified &&
        replayAnchorSyncVerified &&
        interiorThermalVerified &&
        liveTemperatureRateVerified &&
        crustAgeVerified &&
        flyFootSupportVerified &&
        playerLocomotionVerified &&
        lightingAndShadowsVerified &&
        surfaceFresnelVerified &&
        surfaceMaterialGrainVerified &&
        thinVoxelShadowVerified &&
        surfaceQuadCapacityVerified &&
        cameraSubmergenceVerified &&
        surfaceProbeIntersectionsVerified &&
        starsVerified &&
        submergedSkyVerified &&
        skyAndSunVerified &&
        orbitalGlobePickingVerified &&
        markerReliefVerified &&
        horizonSubdivisionVerified &&
        compassMarkerVerified &&
        flatMapVerified &&
        crustAgeOverlayVerified &&
        desktopMapResizeVerified &&
        desktopSpaceInputVerified &&
        geologicalWarpVerified &&
        surfaceBedrockEditVerified &&
        surfaceEditReadbackVerified &&
        surfaceEditAnchorVerified &&
        probeSamplingVerified &&
        surfaceShiftDepthVerified &&
        surfaceInteriorShiftVerified &&
        surfaceLedgerPrecisionVerified &&
        nearSurfaceMotionVerified &&
        submergedLightVerified &&
        routeIndependenceVerified &&
        departureLedgerVerified &&
        productionPassPlanVerified &&
        finalReport.inspectedVoxelColumn.hasValidHit &&
        finalReport.inspectedVoxelColumn.temperatureKelvin >= 1700.0 &&
        finalReport.inspectedVoxelColumn.temperatureKelvin <= 2700.0 &&
        std::abs(finalReport.planetDiagnostics.relativeMassDrift) < 1.0e-5 &&
        std::abs(finalReport.planetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-5;

    std::printf(
        "[gpu-tests] OK=%s | couplingOverlap73=%s | landingPersistence72=%s | radiativeSlice1And76=%s | asyncReadback75=%s | phaseTransition77=%s | enthalpyHandoff78=%s | budgetedReplay74=%s | solarSlice3And79=%s | seamsIdBoundary88To90=%s | timeEngine80To86=%s | anchorSync81And87=%s | interiorSlice41And93=%s | gpuPlanetMassDrift=%+.2e | gpuBudgetDrift=%+.2e | gpuComputeMs=%.3f | gpuRenderMs=%.3f | gpuTotalMs=%.3f | gpuJumpMs=%.3f | planetCells=%u | surfaceCells=%u | pCores=%u | eCores=%u | probeHit=%s (%.2f K)\n",
        gpuTestsPassed ? "true" : "false",
        couplingContractVerified ? "PASS" : "FAIL",
        landingPersistenceVerified ? "PASS" : "FAIL",
        radiativeCoolingVerified ? "PASS" : "FAIL",
        asyncReadbackVerified ? "PASS" : "FAIL",
        phaseTransitionVerified ? "PASS" : "FAIL",
        enthalpyHandoffVerified ? "PASS" : "FAIL",
        budgetedReplayVerified ? "PASS" : "FAIL",
        solarAstronomyVerified ? "PASS" : "FAIL",
        seamsIdentityBoundaryVerified ? "PASS" : "FAIL",
        timeEngineVerified ? "PASS" : "FAIL",
        replayAnchorSyncVerified ? "PASS" : "FAIL",
        interiorThermalVerified ? "PASS" : "FAIL",
        finalReport.planetDiagnostics.relativeMassDrift,
        finalReport.planetDiagnostics.relativeEnergyBudgetDrift,
        averageGpuComputeMilliseconds,
        averageGpuRenderMilliseconds,
        averageGpuComputeMilliseconds + averageGpuRenderMilliseconds,
        averageGpuJumpMilliseconds,
        finalReport.gpuPlanetCellCount,
        finalReport.gpuSurfaceCellCount,
        finalReport.performanceCoreWorkerCount,
        finalReport.efficiencyCoreWorkerCount,
        finalReport.inspectedVoxelColumn.hasValidHit ? "true" : "false",
        finalReport.inspectedVoxelColumn.temperatureKelvin
    );

    diagnosticHud.shutdown();
    worldRenderer.shutdown();
    gpuSimulationEngine.shutdown();
    graphicsDevice.shutdown();
    SDL_DestroyWindow(hiddenWindow);
    SDL_Quit();
    return gpuTestsPassed ? 0 : 1;
}
