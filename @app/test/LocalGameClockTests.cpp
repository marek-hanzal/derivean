#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "ui/fn/FormatLocalGameClock.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL_gpu.h>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <string_view>

namespace derivean::application::test {
namespace {

bool verifyCalendarFormatting() {
    constexpr double earthDaySeconds = 86400.0;
    // At 4.5 billion calendar years, a double cannot retain one 60 Hz tick or the date's minute boundary.
    constexpr double deepEpochDays = 11250000.0 * 146097.0;
    struct CalendarCase {
        simulation::astronomy::DoubleDoubleValue elapsedMeanSolarDays;
        double longitudeDegrees;
        std::string_view expected;
    };
    constexpr CalendarCase cases[]{
        {{}, 0.0, "01 Jan 2000 · 12:00 UTC"},
        {{}, 7.49, "01 Jan 2000 · 12:00 UTC"},
        {{}, 7.5, "01 Jan 2000 · 13:00 UTC+1"},
        {{}, -7.5, "01 Jan 2000 · 11:00 UTC-1"},
        {{(39600.0 - 0.02) / earthDaySeconds, 0.0}, 15.0, "01 Jan 2000 · 23:59 UTC+1"},
        {{39600.0 / earthDaySeconds, 0.0}, 15.0, "02 Jan 2000 · 00:00 UTC+1"},
        {{-60.0 / earthDaySeconds, 0.0}, 179.99, "01 Jan 2000 · 23:59 UTC+12"},
        {{-60.0 / earthDaySeconds, 0.0}, -179.99, "31 Dec 1999 · 23:59 UTC-12"},
        {{}, 179.99, "02 Jan 2000 · 00:00 UTC+12"},
        {{}, -179.99, "01 Jan 2000 · 00:00 UTC-12"},
        {{0.25, 0.0}, 0.0, "01 Jan 2000 · 18:00 UTC"},
        {{59.0, 0.0}, 0.0, "29 Feb 2000 · 12:00 UTC"},
        {{deepEpochDays, -1.0 / (60.0 * earthDaySeconds)}, 180.0, "01 Jan 4500002000 · 23:59 UTC+12"},
        {{deepEpochDays, 0.0}, 180.0, "02 Jan 4500002000 · 00:00 UTC+12"},
    };
    for (const auto& testCase : cases) {
        const auto actual = ui::formatLocalGameClock(
            testCase.elapsedMeanSolarDays, testCase.longitudeDegrees
        );
        if (actual != testCase.expected) {
            std::fprintf(stderr, "[test-240] Calendar expected '%s', displayed '%s'.\n",
                         testCase.expected.data(), actual.c_str());
            return false;
        }
    }
    return true;
}

bool verifyTidalClockProgress(engine::world::SimulationWorldState& worldState) {
    using namespace engine::world;
    using simulation::astronomy::evaluatePlanetaryAstronomy;
    const auto& astronomy = worldState.planetConfiguration.astronomyConfiguration;
    const double initialDaySeconds = evaluatePlanetaryAstronomy(astronomy, 0.0).solarDaySeconds;
    constexpr double julianYearSeconds = 365.25 * 86400.0;
    constexpr double stepSeconds = 1.0 / 60.0;
    // At these ages the day length changes by far less than this (~9 microseconds) over half a day.
    constexpr double dayFractionTolerance = 1.0e-10;
    const auto reportCalendarDays = [&] {
        return buildFrameDiagnosticReport(worldState, {}, 16.0f / 9.0f, 0.5f, 0.5f, 60.0).worldElapsedMeanSolarDays;
    };

    for (const double elapsedYears : {1.0e8, 4.5e9}) {
        // Seed the clock at the end of a jump to exercise report and calendar plumbing at geological epochs.
        const double elapsedSeconds = elapsedYears * julianYearSeconds;
        setWorldSimulationClockSeconds(worldState, elapsedSeconds);
        const auto start = reportCalendarDays();
        const double currentDaySeconds = evaluatePlanetaryAstronomy(astronomy, elapsedSeconds).solarDaySeconds;
        if (!(elapsedSeconds / currentDaySeconds < start.highPart && start.highPart < elapsedSeconds / initialDaySeconds)) {
            std::fprintf(stderr, "[test-324] Calendar day count is outside the spin-down bounds at %.0f years.\n",
                         elapsedYears);
            return false;
        }
        for (const double durationSeconds : {currentDaySeconds / 2.0, stepSeconds}) {
            setWorldSimulationClockSeconds(worldState, elapsedSeconds);
            advanceWorldSimulationClock(worldState, durationSeconds);
            const auto end = reportCalendarDays();
            const double advancedDays = (end.highPart - start.highPart) + (end.lowPart - start.lowPart);
            const double expectedDays = durationSeconds / currentDaySeconds;
            if (!(std::abs(advancedDays - expectedDays) <= dayFractionTolerance)) {
                std::fprintf(stderr, "[test-324] Calendar at %.0f years advanced %.12g days in %.12g s, expected %.12g.\n",
                             elapsedYears, advancedDays, durationSeconds, expectedDays);
                return false;
            }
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
    const auto tidalAstronomy = astronomy;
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
    if (!clockMatches(diagnosticHud, *context, worldState, "02 Jan 2000 · 00:00 UTC")) {
        return false;
    }
    astronomy = tidalAstronomy;
    return verifyTidalClockProgress(worldState);
}

} // namespace derivean::application::test
