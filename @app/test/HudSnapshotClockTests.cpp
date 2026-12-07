#include "GpuContractTests.hpp"

#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/fn/ApplyHudTelemetry.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <cmath>
#include <cstdio>
#include <string_view>

namespace derivean::application::test {

namespace {

bool hudMatchesSnapshot(
    Rml::ElementDocument& document,
    const engine::world::FrameDiagnosticReport& report,
    std::string_view expectedClock,
    std::string_view expectedSnapshot,
    std::string_view expectedTemperature
) {
    ui::applyTelemetryReportToDocument(document, report);
    const auto textMatches = [&](const char* identifier, std::string_view expected) {
        auto* element = document.GetElementById(identifier);
        if (element == nullptr) {
            std::fprintf(stderr, "[test-223] HUD element %s is missing.\n", identifier);
            return false;
        }
        const auto text = element->GetInnerRML();
        if (text != expected) {
            std::fprintf(stderr, "[test-223] HUD element %s displayed '%s'.\n", identifier, text.c_str());
            return false;
        }
        return true;
    };
    return textMatches("time-badge", expectedClock) &&
        textMatches("planetary-snapshot-time", expectedSnapshot) &&
        textMatches("global-temperature-range", expectedTemperature);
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
    const auto recordedSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 0.0, 1U);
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
    const bool passed = reportPassed && hudPassed;

    const auto& before = duringReadbackReport.planetDiagnostics;
    const auto& after = afterReadbackReport.planetDiagnostics;
    std::printf(
        "[test-223] Snapshot before poll (%.0f s, %llu, %.3f K) and after poll (%.0f s, %llu, %.3f K): %s\n",
        before.elapsedTimeSeconds, static_cast<unsigned long long>(before.completedStepCount), before.meanTemperatureKelvin,
        after.elapsedTimeSeconds, static_cast<unsigned long long>(after.completedStepCount), after.meanTemperatureKelvin,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
