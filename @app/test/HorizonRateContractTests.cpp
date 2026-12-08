#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "ui/fn/ApplyHudTelemetry.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"

#include <RmlUi/Core/Core.h>
#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstdio>
#include <limits>
#include <numbers>
#include <string_view>

namespace derivean::application::test {

bool verifyHorizonInspectionRates348(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    constexpr float viewportAspectRatio = 16.0f / 9.0f;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    auto& seedState = worldState.initialPlanetState;
    std::ranges::fill(seedState.bedrockElevationMeters, 0.0);
    std::ranges::fill(seedState.fluidDepthMeters, worldState.planetConfiguration.referenceFluidDepthMeters);
    std::ranges::fill(seedState.depthRateMetersPerSecond, 0.125);
    std::ranges::fill(seedState.temperatureRateKelvinPerSecond, -0.5);
    worldState.currentPlanetState = seedState;
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;
    worldState.cameraState.isWalkModeEnabled = false;
    worldState.cameraState.surfacePositionMeters = {0.0f, 5000.0f, 0.0f};
    worldState.cameraState.surfacePitchRadians = -0.25f;
    worldState.cameraState.surfaceYawRadians = std::numbers::pi_v<float> / 2.0f;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    // The signalled readback must restore the seeded rates from the resident GPU buffers.
    auto& snapshot = worldState.currentPlanetState;
    std::ranges::fill(snapshot.depthRateMetersPerSecond, 0.0);
    std::ranges::fill(snapshot.temperatureRateKelvinPerSecond, 0.0);
    if (!simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        return false;
    }

    const auto ray = camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState, camera::ViewMode::SurfaceVoxels, viewportAspectRatio, 0.5f, 0.5f
    );
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, 0.0, ray.origin, ray.directionUnit, false);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool submitted = fence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (!submitted) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    const auto& localProbe = simulationEngine.latestProbeResult();
    if (!localProbe.hasCrosshairRaySample || localProbe.hitFoundFlag > 0.5f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#348): expected a completed local ray miss outside D3.\n");
        return false;
    }

    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 1280U, 720U, 1.0f)) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    if (document == nullptr) {
        return false;
    }
    const auto* depthRateElement = document->GetElementById("inspect-depth-rate");
    const auto* temperatureRateElement = document->GetElementById("inspect-temperature-rate");
    if (depthRateElement == nullptr || temperatureRateElement == nullptr) {
        return false;
    }

    const auto checkHud = [&](const char* description, std::string_view expectedDepthRate,
                              std::string_view expectedTemperatureRate) {
        const auto report = world::buildFrameDiagnosticReport(
            worldState, localProbe, viewportAspectRatio, 0.5f, 0.5f, 60.0
        );
        ui::applyTelemetryReportToDocument(*document, report);
        const auto depthRate = depthRateElement->GetInnerRML();
        const auto temperatureRate = temperatureRateElement->GetInnerRML();
        const auto& hit = report.inspectedVoxelColumn;
        const bool passed = hit.hasValidHit && hit.localEastMeters > 18000.0 && hit.localEastMeters < 25000.0 &&
            depthRate == expectedDepthRate && temperatureRate == expectedTemperatureRate;
        std::printf(
            "[test-gpu] #348 %s at E=%.3f km: depth '%s', temperature '%s' (%s)\n",
            description, hit.localEastMeters * 0.001, depthRate.c_str(), temperatureRate.c_str(), passed ? "PASS" : "FAIL"
        );
        return passed;
    };

    bool passed = checkHud("confirmed GPU readback", "+0.1250 m/s", "-5.0000e-01 K/s");
    // Controlled variants of the last readback exercise signs and independently unavailable fields.
    std::ranges::fill(snapshot.depthRateMetersPerSecond, -0.125);
    std::ranges::fill(snapshot.temperatureRateKelvinPerSecond, 0.5);
    passed = checkHud("opposite signs", "-0.1250 m/s", "+5.0000e-01 K/s") && passed;
    std::ranges::fill(snapshot.depthRateMetersPerSecond, 0.0);
    std::ranges::fill(snapshot.temperatureRateKelvinPerSecond, 0.0);
    passed = checkHud("measured zero", "+0.0000 m/s", "+0.0000e+00 K/s") && passed;
    snapshot.depthRateMetersPerSecond.clear();
    passed = checkHud("missing depth rate", "-", "+0.0000e+00 K/s") && passed;
    snapshot.depthRateMetersPerSecond.resize(worldState.planetGrid.totalCellCount, 0.0);
    std::ranges::fill(snapshot.temperatureRateKelvinPerSecond, std::numeric_limits<double>::quiet_NaN());
    return checkHud("invalid temperature rate", "+0.0000 m/s", "-") && passed;
}

} // namespace derivean::application::test
