#include "GpuContractTests.hpp"

#include "frame/fn/RecordSimulationAndCaptureTelemetry.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/fn/ApplyHudTelemetry.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <cmath>
#include <cstdio>
#include <string_view>

namespace derivean::application::test {

namespace {

bool elementTextMatches(Rml::ElementDocument& document, const char* identifier, std::string_view expected) {
    auto* element = document.GetElementById(identifier);
    if (element == nullptr) {
        std::fprintf(stderr, "[test-gpu] HUD element %s is missing.\n", identifier);
        return false;
    }
    const auto text = element->GetInnerRML();
    if (text != expected) {
        std::fprintf(stderr, "[test-gpu] HUD element %s displayed '%s'.\n", identifier, text.c_str());
        return false;
    }
    return true;
}

bool hudMatchesSnapshot(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report,
    std::string_view expectedClock,
    std::string_view expectedSnapshot,
    std::string_view expectedTemperature
) {
    ui::applyTelemetryReportToDocument(document, report);
    return elementTextMatches(document, "time-badge", expectedClock) &&
        elementTextMatches(document, "planetary-snapshot-time", expectedSnapshot) &&
        elementTextMatches(document, "global-temperature-range", expectedTemperature);
}

bool verifyOrbitalTimeButtons(ui::DiagnosticHud& diagnosticHud, Rml::ElementDocument& document) {
    using Action = orbit::DesktopTimeControl::Action;
    auto* context = document.GetContext();
    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document.GetElementById(identifier);
        if (button == nullptr) {
            return std::optional<orbit::DesktopTimeControl>{};
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) +
            0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        if (!diagnosticHud.processMouseButtonDown(center.x, center.y, 0) ||
            !diagnosticHud.processMouseButtonUp(center.x, center.y, 0)) {
            return std::optional<orbit::DesktopTimeControl>{};
        }
        return diagnosticHud.consumePendingTimeControl();
    };
    engine::world::FrameDiagnosticReport report;
    diagnosticHud.updateTelemetry(report);
    const auto jump = click("jump-billion-years");
    const auto pause = click("pause-time");
    const auto live = click("live-time");
    constexpr double billionYearsSeconds = 1'000'000'000.0 * 365.25 * 86400.0;
    report.orbitalTimeJump = engine::world::OrbitalTimeJump{{}, {billionYearsSeconds, 0.0}};
    diagnosticHud.updateTelemetry(report);
    const auto stop = click("stop-time-jump");
    const bool passed = jump && jump->action == Action::Jump && jump->durationSeconds == billionYearsSeconds &&
        pause && pause->action == Action::Pause && live && live->action == Action::Live &&
        stop && stop->action == Action::Stop;
    std::printf("[test-196] Pointer hit-testing for +1 Gy, Pause, 1× and Stop: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

bool verifySameFrameOrbitalJump(
    const render::device::GraphicsDevice& graphicsDevice,
    Rml::ElementDocument& document
) {
    constexpr double secondsPerJulianYear = 365.25 * 86400.0;
    constexpr double initialSeconds = 12'000.0 * secondsPerJulianYear;
    constexpr double jumpSeconds = 1'000.0 * secondsPerJulianYear;
    constexpr float aspectRatio = 16.0f / 9.0f;

    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
    worldState.isSimulationPaused = true;
    engine::world::setWorldSimulationClockSeconds(worldState, initialSeconds);
    worldState.initialPlanetState.elapsedTimeSeconds = initialSeconds;
    worldState.initialPlanetState.elapsedSimulationClock = engine::world::readWorldSimulationClock(worldState);
    worldState.currentPlanetState = worldState.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        return false;
    }
    engine::world::queueOrbitalTimeWarpDuration(worldState, jumpSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }

    const auto report = frame::recordSimulationAndCaptureTelemetry(
        commandBuffer, simulationEngine, worldState, aspectRatio, {0.5f, 0.5f}, 60.0, 0.0, true
    );
    // The desktop flow uses this clock for the same frame's astronomy, before submission.
    const double renderSeconds = simulation::time::toTotalSeconds(engine::world::readWorldSimulationClock(worldState));
    const double reportSeconds = simulation::time::toTotalSeconds(report.worldElapsedSimulationClock);
    ui::applyTelemetryReportToDocument(document, report);
    const bool liveTextMatches = elementTextMatches(document, "time-badge", "[JUMP] t = 13.00 ky") &&
        elementTextMatches(document, "time-jump-progress-label", "100% · Complete") &&
        document.GetElementById("warp-1d") == nullptr;
    const bool snapshotTextMatches = elementTextMatches(document, "planetary-snapshot-time", "12.00 ky · step 0");

    SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(submittedFence, true, &worldState);
    const bool passed = submittedFence != nullptr && renderSeconds == initialSeconds + jumpSeconds &&
        reportSeconds == renderSeconds && report.worldCompletedSimulationSteps == 1ULL &&
        report.planetDiagnostics.elapsedTimeSeconds == initialSeconds &&
        report.planetDiagnostics.completedStepCount == 0ULL && liveTextMatches && snapshotTextMatches;
    std::printf(
        "[test-329] Render %.2f ky, live HUD %.2f ky, snapshot %.2f ky: %s\n",
        renderSeconds / (1'000.0 * secondsPerJulianYear), reportSeconds / (1'000.0 * secondsPerJulianYear),
        report.planetDiagnostics.elapsedTimeSeconds / (1'000.0 * secondsPerJulianYear), passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifyHudSnapshotClock(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double jumpSeconds = 6.0 * 3600.0;
    constexpr double initialTemperatureKelvin = 290.0;
    constexpr double cooledTemperatureKelvin = 288.034;

    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = 1.0;
    configuration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.enableRadiativeCoolingToSpace = true;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        return false;
    }
    const auto buildReport = [&] {
        return engine::world::buildFrameDiagnosticReport(worldState, {}, 16.0f / 9.0f, 0.5f, 0.5f, 60.0);
    };
    const auto initialReport = buildReport();

    engine::world::queueOrbitalTimeWarpDuration(worldState, jumpSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    const auto recordedSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 1U);
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, 0.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, true
    );
    SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(submittedFence, true, &worldState);
    if (submittedFence == nullptr || recordedSteps != 1U) {
        return false;
    }

    // The world has advanced. The HUD has yet to poll the submitted GPU snapshot.
    const auto duringReadbackReport = buildReport();
    simulationEngine.pollCompletedReadbacks(worldState, true);
    const auto afterReadbackReport = buildReport();

    const auto snapshotMatches = [](const engine::world::FrameDiagnosticReport& report, double seconds,
                                    std::uint64_t steps, double temperatureKelvin) {
        const auto& snapshot = report.planetDiagnostics;
        return snapshot.elapsedTimeSeconds == seconds &&
            simulation::time::toTotalSeconds(snapshot.elapsedSimulationClock) == seconds &&
            snapshot.completedStepCount == steps && std::abs(snapshot.meanTemperatureKelvin - temperatureKelvin) < 0.02;
    };
    const auto worldClockMatches = [](const engine::world::FrameDiagnosticReport& report,
                                      double seconds, std::uint64_t steps) {
        return simulation::time::toTotalSeconds(report.worldElapsedSimulationClock) == seconds &&
            report.worldCompletedSimulationSteps == steps;
    };
    const bool reportPassed =
        worldClockMatches(initialReport, 0.0, 0ULL) &&
        worldClockMatches(duringReadbackReport, jumpSeconds, 1ULL) &&
        worldClockMatches(afterReadbackReport, jumpSeconds, 1ULL) &&
        snapshotMatches(initialReport, 0.0, 0ULL, initialTemperatureKelvin) &&
        snapshotMatches(duringReadbackReport, 0.0, 0ULL, initialTemperatureKelvin) &&
        snapshotMatches(afterReadbackReport, jumpSeconds, 1ULL, cooledTemperatureKelvin);

    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, 1280U, 720U, 1.0f)) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    const bool hudPassed = document != nullptr &&
        hudMatchesSnapshot(*document, initialReport, "[PAUSED] t = 0.0 s", "0.0 s · step 0", "290 / 290 / 290 K") &&
        hudMatchesSnapshot(
            *document, duringReadbackReport, "[PAUSED] t = 21600.0 s", "0.0 s · step 0", "290 / 290 / 290 K"
        ) &&
        hudMatchesSnapshot(
            *document, afterReadbackReport, "[PAUSED] t = 21600.0 s", "21600.0 s · step 1", "288 / 288 / 288 K"
        );
    simulationEngine.shutdown();
    const bool sameFramePassed = document != nullptr && verifySameFrameOrbitalJump(graphicsDevice, *document);
    const bool buttonsPassed = document != nullptr && verifyOrbitalTimeButtons(diagnosticHud, *document);
    const bool passed = reportPassed && hudPassed;

    const auto& before = duringReadbackReport.planetDiagnostics;
    const auto& after = afterReadbackReport.planetDiagnostics;
    std::printf(
        "[test-223] Snapshot before poll (%.0f s, %llu, %.3f K) and after poll (%.0f s, %llu, %.3f K): %s\n",
        before.elapsedTimeSeconds, static_cast<unsigned long long>(before.completedStepCount), before.meanTemperatureKelvin,
        after.elapsedTimeSeconds, static_cast<unsigned long long>(after.completedStepCount), after.meanTemperatureKelvin,
        passed ? "PASS" : "FAIL"
    );
    return passed && sameFramePassed && buttonsPassed;
}

} // namespace derivean::application::test
