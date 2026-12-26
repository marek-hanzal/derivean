#include "chronology/constant/JulianTime.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/PrimeMeridianOverlayGpuTestHelper.hpp"
#include "ui/planet/fn/PlanetaryClockHud.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <string>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool boundsOverlap(const ElementBounds& first, const ElementBounds& second) noexcept {
    const float firstRight = first.left + first.width;
    const float firstBottom = first.top + first.height;
    const float secondRight = second.left + second.width;
    const float secondBottom = second.top + second.height;
    return first.left < secondRight && firstRight > second.left && first.top < secondBottom && firstBottom > second.top;
}

[[nodiscard]] bool verifyPlanetaryClockFormattingContracts() {
    using simulation::chronology::planetGenerationEnd;
    using simulation::chronology::secondsPerJulianYear;
    using simulation::time::advanceSimulationClock;
    using simulation::time::makeSimulationClock;

    const auto checkEqual = [](const std::string& actual, const char* expected) {
        if (actual != expected) {
            std::fprintf(stderr, "[clock-hud-test] Mismatch: got='%s' expected='%s'\n", actual.c_str(), expected);
            return false;
        }
        return true;
    };

    bool passed = true;
    const auto fiveHundredMillionYears = makeSimulationClock(500.0e6 * secondsPerJulianYear);
    const auto preCalendarReading = ui::buildPlanetaryClockReading(fiveHundredMillionYears, 174.17);
    passed &= !preCalendarReading.calendarActive && preCalendarReading.inspectorCalendarLabel.empty() &&
              preCalendarReading.utcOffsetHours == 12 && preCalendarReading.hudPillLabel.find("500 Myr · ") == 0U &&
              preCalendarReading.hudPillLabel.find("UTC+12") != std::string::npos &&
              preCalendarReading.hudPillLabel.find("Dec") == std::string::npos;

    const auto justBeforeEpoch = advanceSimulationClock(planetGenerationEnd, -0.5);
    const auto beforeEpochUtc = ui::buildPlanetaryClockReading(justBeforeEpoch, 0.0);
    passed &= !beforeEpochUtc.calendarActive && beforeEpochUtc.inspectorCalendarLabel.empty() &&
              checkEqual(beforeEpochUtc.hudPillLabel, "4.57 Gyr · 23:59 UTC");

    const auto epochUtc = ui::buildPlanetaryClockReading(planetGenerationEnd, 0.0);
    const auto epochEastOne = ui::buildPlanetaryClockReading(planetGenerationEnd, 15.0);
    const auto epochWestFive = ui::buildPlanetaryClockReading(planetGenerationEnd, -75.0);
    const auto epochWestTwelve = ui::buildPlanetaryClockReading(planetGenerationEnd, -180.0);
    const auto epochEastTwelve = ui::buildPlanetaryClockReading(planetGenerationEnd, 180.0);
    const auto epochPlusFifteenMinutes =
        ui::buildPlanetaryClockReading(advanceSimulationClock(planetGenerationEnd, 900.0), 0.0);

    passed &= epochUtc.calendarActive && checkEqual(epochUtc.hudPillLabel, "21 Dec 0000 · 00:00 UTC") &&
              checkEqual(epochUtc.inspectorCalendarLabel, "21 Dec 0000") &&
              checkEqual(epochUtc.inspectorLocalTimeLabel, "00:00:00 UTC") &&
              checkEqual(epochEastOne.hudPillLabel, "21 Dec 0000 · 01:00 UTC+1") &&
              checkEqual(epochWestFive.hudPillLabel, "20 Dec 0000 · 19:00 UTC-5") &&
              checkEqual(epochWestTwelve.hudPillLabel, "20 Dec 0000 · 12:00 UTC-12") &&
              checkEqual(epochEastTwelve.hudPillLabel, "21 Dec 0000 · 12:00 UTC+12") &&
              checkEqual(epochPlusFifteenMinutes.hudPillLabel, "21 Dec 0000 · 00:15 UTC");
    return passed;
}

[[nodiscard]] bool verifyPlanetaryClockHudLayoutAtResolution(render::device::GraphicsDevice& graphicsDevice,
                                                             std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                             bool openInspector) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, widthPixels, heightPixels, 1.0f, openInspector, true)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);
    scene.planet.showInspector(openInspector);
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4U;
    configuration.targetStep = 0U;
    configuration.mixingAmplitude = 0.05;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !scene.planet.applyView(engine::planetView::resetViewCamera(scene.planet.view())).has_value() ||
        !drawTestFrame(graphicsDevice, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    auto* clockPill = desktop.document()->GetElementById("planetaryClockPill");
    auto* navigation = desktop.document()->GetElementById("navigation");
    const auto stageBounds = readElementBoundsLogical(desktop, "stage");
    const auto clockBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
    const auto navigationBounds = readElementBoundsLogical(desktop, "navigation");
    const float stageCenterX = stageBounds.left + stageBounds.width * 0.5f;
    const float clockCenterX = clockBounds.left + clockBounds.width * 0.5f;
    const bool visibleAndCentered = clockPill != nullptr && clockPill->IsVisible(true) && clockBounds.width > 40.0f &&
                                    std::abs(clockCenterX - stageCenterX) < 3.0f;
    const bool noNavigationOverlap =
        navigation == nullptr || !navigation->IsVisible(true) || !boundsOverlap(clockBounds, navigationBounds);
    const std::string preEpochText = clockPill != nullptr ? clockPill->GetInnerRML() : std::string{};
    const bool preEpochNoCalendar = preEpochText.find("0 yr · ") == 0U &&
                                    preEpochText.find("UTC") != std::string::npos &&
                                    preEpochText.find("Dec") == std::string::npos;

    bool inspectorPreEpochPassed = true;
    if (openInspector) {
        auto* runDetails = desktop.document()->GetElementById("runDetails");
        const std::string markup = runDetails != nullptr ? runDetails->GetInnerRML() : std::string{};
        inspectorPreEpochPassed = markup.find("Local time") != std::string::npos &&
                                  markup.find("Solar day") != std::string::npos &&
                                  markup.find("Calendar") == std::string::npos;
    }

    bool postEpochPassed = true;
    if (widthPixels >= 1200U && openInspector) {
        postEpochPassed =
            scene.planet.advance(4U).has_value() && waitPlanetReady(scene.planet) &&
            scene.planet.applyView(engine::planetView::resetViewCamera(scene.planet.view())).has_value() &&
            drawTestFrame(graphicsDevice, desktop, scene);
        if (postEpochPassed) {
            const std::string epochText = clockPill->GetInnerRML();
            const std::string markup = desktop.document()->GetElementById("runDetails")->GetInnerRML();
            postEpochPassed = epochText == "21 Dec 0000 · 00:00 UTC" && markup.find("Calendar") != std::string::npos &&
                              markup.find("21 Dec 0000") != std::string::npos &&
                              markup.find("00:00:00 UTC") != std::string::npos;
        }
        if (postEpochPassed) {
            auto flatWestView = engine::planetView::resetViewCamera(scene.planet.view());
            flatWestView.flatMap = true;
            flatWestView.flatCenterLongitudeRadians = -75.0 * (std::numbers::pi / 180.0);
            postEpochPassed = scene.planet.applyView(flatWestView).has_value() &&
                              drawTestFrame(graphicsDevice, desktop, scene) &&
                              clockPill->GetInnerRML() == "20 Dec 0000 · 19:00 UTC-5";
        }
        if (postEpochPassed) {
            // Verify 3D Surface Mode keeps #planetaryClockPill visible at top-center above #bolideCountdownPill
            // and tracks live surface time progression cleanly (+15 min -> 00:15 UTC).
            postEpochPassed = scene.planet.enterLocalSurface(core::Vector3Double{1.0, 0.0, 0.0}).has_value() &&
                              drawTestFrame(graphicsDevice, desktop, scene);
            if (postEpochPassed) {
                const auto surfaceClockBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
                const auto surfaceStageBounds = readElementBoundsLogical(desktop, "stage");
                const float surfaceStageCenterX = surfaceStageBounds.left + surfaceStageBounds.width * 0.5f;
                const float surfaceClockCenterX = surfaceClockBounds.left + surfaceClockBounds.width * 0.5f;
                postEpochPassed = clockPill->IsVisible(true) && clockPill->GetInnerRML() == "21 Dec 0000 · 00:00 UTC" &&
                                  std::abs(surfaceClockCenterX - surfaceStageCenterX) < 3.0f &&
                                  surfaceClockBounds.top + surfaceClockBounds.height < 45.0f &&
                                  scene.planet.stepSurfaceLiveTime(900.0) &&
                                  drawTestFrame(graphicsDevice, desktop, scene) &&
                                  clockPill->GetInnerRML() == "21 Dec 0000 · 00:15 UTC";
            }
        }
    }

    if (!visibleAndCentered || !noNavigationOverlap || !preEpochNoCalendar || !inspectorPreEpochPassed ||
        !postEpochPassed) {
        std::fprintf(stderr,
                     "[clock-hud-test] Layout check failed at %ux%u inspector=%d centered=%d noNavigationOverlap=%d "
                     "preEpoch=%d inspectorPassed=%d postEpoch=%d text='%s'\n",
                     widthPixels, heightPixels, openInspector ? 1 : 0, visibleAndCentered ? 1 : 0,
                     noNavigationOverlap ? 1 : 0, preEpochNoCalendar ? 1 : 0, inspectorPreEpochPassed ? 1 : 0,
                     postEpochPassed ? 1 : 0, preEpochText.c_str());
    }
    scene.releaseRenderResources();
    return visibleAndCentered && noNavigationOverlap && preEpochNoCalendar && inspectorPreEpochPassed &&
           postEpochPassed;
}

} // namespace

bool verifyPlanetaryClockHudAndPrimeMeridian(render::device::GraphicsDevice& graphicsDevice) {
    const bool formattingPassed = verifyPlanetaryClockFormattingContracts();
    bool desktopClosedPassed = false;
    bool desktopInspectorPassed = false;
    if (SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean Clock HUD Test", 1280, 720, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice desktopGraphics;
        if (desktopGraphics.initialize(hiddenWindow)) {
            desktopClosedPassed = verifyPlanetaryClockHudLayoutAtResolution(desktopGraphics, 1280U, 720U, false);
            desktopInspectorPassed = verifyPlanetaryClockHudLayoutAtResolution(desktopGraphics, 1280U, 720U, true);
            desktopGraphics.shutdown();
        }
        SDL_DestroyWindow(hiddenWindow);
    }
    const bool narrowPassed = verifyPlanetaryClockHudLayoutAtResolution(graphicsDevice, 640U, 360U, false);
    const bool meridianOverlayPassed = verifyPrimeMeridianOverlayOnGlobeAndFlatMap();
    return formattingPassed && desktopClosedPassed && desktopInspectorPassed && narrowPassed && meridianOverlayPassed;
}

} // namespace derivean::application::test
