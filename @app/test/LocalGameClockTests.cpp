#include "GpuContractTests.hpp"

#include "planet/fn/InitializePlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "ui/fn/FormatLocalGameClock.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL_gpu.h>
#include <cstdio>
#include <numbers>
#include <string_view>

namespace derivean::application::test {
namespace {

bool verifyCalendarFormatting() {
    constexpr double earthDaySeconds = 86400.0;
    constexpr double shortDaySeconds = 18720.0;
    // At 4.5 billion calendar years, a double cannot retain one 60 Hz tick or the date's minute boundary.
    constexpr double deepEpochSeconds = 11250000.0 * 146097.0 * earthDaySeconds;
    struct CalendarCase {
        simulation::time::SimulationClock worldClock;
        double solarDaySeconds;
        double longitudeDegrees;
        std::string_view expected;
    };
    constexpr CalendarCase cases[]{
        {{}, earthDaySeconds, 0.0, "01 Jan 2000 · 12:00 UTC"},
        {{}, earthDaySeconds, 7.49, "01 Jan 2000 · 12:00 UTC"},
        {{}, earthDaySeconds, 7.5, "01 Jan 2000 · 13:00 UTC+1"},
        {{}, earthDaySeconds, -7.5, "01 Jan 2000 · 11:00 UTC-1"},
        {{39600.0, -0.02}, earthDaySeconds, 15.0, "01 Jan 2000 · 23:59 UTC+1"},
        {{39600.0, 0.0}, earthDaySeconds, 15.0, "02 Jan 2000 · 00:00 UTC+1"},
        {{-60.0, 0.0}, earthDaySeconds, 179.99, "01 Jan 2000 · 23:59 UTC+12"},
        {{-60.0, 0.0}, earthDaySeconds, -179.99, "31 Dec 1999 · 23:59 UTC-12"},
        {{}, earthDaySeconds, 179.99, "02 Jan 2000 · 00:00 UTC+12"},
        {{}, earthDaySeconds, -179.99, "01 Jan 2000 · 00:00 UTC-12"},
        {{shortDaySeconds / 4.0, 0.0}, shortDaySeconds, 0.0, "01 Jan 2000 · 18:00 UTC"},
        {{59.0 * earthDaySeconds, 0.0}, earthDaySeconds, 0.0, "29 Feb 2000 · 12:00 UTC"},
        {{deepEpochSeconds, -1.0 / 60.0}, earthDaySeconds, 180.0, "01 Jan 4500002000 · 23:59 UTC+12"},
        {{deepEpochSeconds, 0.0}, earthDaySeconds, 180.0, "02 Jan 4500002000 · 00:00 UTC+12"},
    };
    for (const auto& testCase : cases) {
        const auto actual = ui::formatLocalGameClock(
            testCase.worldClock, testCase.solarDaySeconds, testCase.longitudeDegrees
        );
        if (actual != testCase.expected) {
            std::fprintf(stderr, "[test-240] Calendar expected '%s', displayed '%s'.\n",
                         testCase.expected.data(), actual.c_str());
            return false;
        }
    }
    return true;
}

bool clockMatches(
    ui::DiagnosticHud& diagnosticHud,
    Rml::Context& context,
    const engine::world::SimulationWorldState& worldState,
    std::string_view expected
) {
    diagnosticHud.updateTelemetry(
        engine::world::buildFrameDiagnosticReport(worldState, {}, 16.0f / 9.0f, 0.5f, 0.5f, 60.0)
    );
    context.Update();
    const auto* clock = context.GetDocument(0)->GetElementById("local-game-clock");
    if (clock == nullptr || clock->IsVisible(true) != !expected.empty() || clock->GetInnerRML() != expected) {
        std::fprintf(stderr, "[test-240] HUD expected '%s', displayed '%s' (visible=%d).\n",
                     expected.empty() ? "" : expected.data(), clock == nullptr ? "<missing>" : clock->GetInnerRML().c_str(),
                     clock != nullptr && clock->IsVisible(true));
        return false;
    }
    return true;
}

} // namespace

bool verifyLocalGameClock(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyCalendarFormatting()) {
        return false;
    }
    using namespace engine::world;
    using engine::camera::ViewMode;
    constexpr double solarDaySeconds = 43200.0;
    constexpr double jumpSeconds = solarDaySeconds / 2.0;
    auto worldState = createInitialSimulationWorld(42ULL);
    auto& configuration = worldState.planetConfiguration;
    auto& astronomy = configuration.astronomyConfiguration;
    // A fixed 12-hour mean solar day gives an independently predictable midnight jump.
    astronomy.enableTidalSpinEvolution = false;
    astronomy.orbitalPeriodSeconds = 2.0 * solarDaySeconds;
    astronomy.presentSiderealAngularVelocityRadiansPerSecond = 3.0 * std::numbers::pi / solarDaySeconds;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, configuration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine simulationEngine;
    ui::DiagnosticHud diagnosticHud;
    if (!simulationEngine.initialize(graphicsDevice, worldState) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(worldState) ||
        !diagnosticHud.initialize(graphicsDevice, 1280U, 720U, 1.0f)) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    if (context == nullptr || context->GetNumDocuments() == 0) {
        return false;
    }

    // Land 11 m west of the UTC+1 boundary and walk east without reanchoring.
    const auto landingDirection = simulation::sphere::computeDirectionFromGeographicDegrees(0.0, 7.4999);
    landAtPlanetDirection(worldState, landingDirection);
    if (!clockMatches(diagnosticHud, *context, worldState, {})) {
        return false;
    }
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (!clockMatches(diagnosticHud, *context, worldState, "01 Jan 2000 · 12:00 UTC")) {
        return false;
    }
    worldState.isSimulationPaused = true;
    moveSurfaceCameraAndReanchor(worldState, 20.0f, 0.0f, 0.0f);
    if (!clockMatches(diagnosticHud, *context, worldState, "01 Jan 2000 · 13:00 UTC+1")) {
        return false;
    }

    switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
    queueOrbitalTimeWarpDuration(worldState, jumpSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    const auto steps = simulationEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, worldState, 0.0, 1U);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (fence == nullptr || steps != 1U || !clockMatches(diagnosticHud, *context, worldState, {})) {
        return false;
    }

    landAtPlanetDirection(worldState, landingDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    return clockMatches(diagnosticHud, *context, worldState, "02 Jan 2000 · 00:00 UTC");
}

} // namespace derivean::application::test
