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
    const bool hiddenOnGlobe = clockPill != nullptr && !clockPill->IsVisible(true);

    bool inspectorPreEpochPassed = true;
    if (openInspector) {
        auto* runDetails = desktop.document()->GetElementById("runDetails");
        const std::string markup = runDetails != nullptr ? runDetails->GetInnerRML() : std::string{};
        inspectorPreEpochPassed = markup.find("Local time") != std::string::npos &&
                                  markup.find("Solar day") != std::string::npos &&
                                  markup.find("Calendar") == std::string::npos;
    }

    // Enter 3D Surface Mode at pre-epoch (0 yr) to verify centered 3D clock pill (planetary time only, no calendar).
    bool surfacePreEpochPassed = scene.planet.enterLocalSurface(core::Vector3Double{1.0, 0.0, 0.0}).has_value() &&
                                 drawTestFrame(graphicsDevice, desktop, scene);
    std::string preEpochText{};
    if (surfacePreEpochPassed) {
        const auto stageBounds = readElementBoundsLogical(desktop, "stage");
        const auto clockBounds = readElementBoundsLogical(desktop, "planetaryClockPill");
        const float stageCenterX = stageBounds.left + stageBounds.width * 0.5f;
        const float clockCenterX = clockBounds.left + clockBounds.width * 0.5f;
        preEpochText = clockPill != nullptr ? clockPill->GetInnerRML() : std::string{};
        surfacePreEpochPassed = clockPill != nullptr && clockPill->IsVisible(true) && clockBounds.width > 40.0f &&
                                std::abs(clockCenterX - stageCenterX) < 3.0f &&
                                clockBounds.top + clockBounds.height < 45.0f && preEpochText.find("0 yr · ") == 0U &&
                                preEpochText.find("UTC") != std::string::npos &&
                                preEpochText.find("Dec") == std::string::npos;
        // Verify pointer pass-through on the top-center 3D clock pill (pointer-events: none).
        if (surfacePreEpochPassed && openInspector) {
            sendMouseMotion(desktop, clockCenterX, clockBounds.top + clockBounds.height * 0.5f);
            Rml::Element* hoveredElement = desktop.document()->GetContext()->GetHoverElement();
            const std::string hoveredIdentifier = hoveredElement != nullptr ? hoveredElement->GetId() : std::string{};
            surfacePreEpochPassed =
                hoveredIdentifier != "planetaryClockPill" && hoveredIdentifier != "planetaryClockBar";
        }
        // Verify opening Pause Menu -> New Planet -> Esc on a paused planet hides and restores the 3D clock label.
        if (surfacePreEpochPassed) {
            sendKeyDown(desktop, SDLK_ESCAPE);
            auto* pauseMenu = desktop.document()->GetElementById("pauseMenu");
            const bool pauseMenuOpened = pauseMenu != nullptr && pauseMenu->IsVisible(true);
            const auto newPlanetBounds = readElementBoundsLogical(desktop, "menuNewPlanet");
            const float newPlanetX = newPlanetBounds.left + newPlanetBounds.width * 0.5f;
            const float newPlanetY = newPlanetBounds.top + newPlanetBounds.height * 0.5f;
            sendMouseMotion(desktop, newPlanetX, newPlanetY);
            sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, newPlanetX, newPlanetY);
            sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, newPlanetX, newPlanetY);
            auto* setupPanel = desktop.document()->GetElementById("setup");
            const bool setupOpened = setupPanel != nullptr && setupPanel->IsVisible(true);
            const bool hiddenDuringSetup = !clockPill->IsVisible(true);
            sendKeyDown(desktop, SDLK_ESCAPE);
            const bool restoredAfterCancel = drawTestFrame(graphicsDevice, desktop, scene) &&
                                             clockPill->IsVisible(true) && clockPill->GetInnerRML() == preEpochText;
            surfacePreEpochPassed = pauseMenuOpened && setupOpened && hiddenDuringSetup && restoredAfterCancel;
        }
        // Opening map overlay in 3D hides the 3D top-center clock pill cleanly.
        if (surfacePreEpochPassed) {
            surfacePreEpochPassed = scene.planet.setSurfaceMapOverlay(true).has_value() &&
                                    drawTestFrame(graphicsDevice, desktop, scene) && !clockPill->IsVisible(true) &&
                                    scene.planet.leaveLocalSurface().has_value() &&
                                    drawTestFrame(graphicsDevice, desktop, scene) && !clockPill->IsVisible(true);
        }
    }

    bool postEpochPassed = true;
    if (widthPixels >= 1200U && openInspector) {
        postEpochPassed =
            scene.planet.advance(4U).has_value() && waitPlanetReady(scene.planet) &&
            scene.planet.applyView(engine::planetView::resetViewCamera(scene.planet.view())).has_value() &&
            drawTestFrame(graphicsDevice, desktop, scene);
        if (postEpochPassed) {
            const std::string markup = desktop.document()->GetElementById("runDetails")->GetInnerRML();
            postEpochPassed = !clockPill->IsVisible(true) && markup.find("Calendar") != std::string::npos &&
                              markup.find("21 Dec 0000") != std::string::npos &&
                              markup.find("00:00:00 UTC") != std::string::npos;
        }
        if (postEpochPassed) {
            auto flatWestView = engine::planetView::resetViewCamera(scene.planet.view());
            flatWestView.flatMap = true;
            flatWestView.flatCenterLongitudeRadians = -75.0 * (std::numbers::pi / 180.0);
            postEpochPassed = scene.planet.applyView(flatWestView).has_value() && scene.planet.pick(0.5, 0.5) &&
                              drawTestFrame(graphicsDevice, desktop, scene) && !clockPill->IsVisible(true);
            const std::string westMarkup = desktop.document()->GetElementById("runDetails")->GetInnerRML();
            postEpochPassed = postEpochPassed && westMarkup.find("20 Dec 0000") != std::string::npos &&
                              westMarkup.find("19:00:00 UTC-5") != std::string::npos;
        }
        if (postEpochPassed) {
            // Verify 3D Surface Mode shows #planetaryClockPill at top-center above #bolideCountdownPill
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

    if (!hiddenOnGlobe || !surfacePreEpochPassed || !inspectorPreEpochPassed || !postEpochPassed) {
        std::fprintf(stderr,
                     "[clock-hud-test] Layout check failed at %ux%u inspector=%d hiddenOnGlobe=%d surfacePreEpoch=%d "
                     "inspectorPassed=%d postEpoch=%d text='%s'\n",
                     widthPixels, heightPixels, openInspector ? 1 : 0, hiddenOnGlobe ? 1 : 0,
                     surfacePreEpochPassed ? 1 : 0, inspectorPreEpochPassed ? 1 : 0, postEpochPassed ? 1 : 0,
                     preEpochText.c_str());
    }
    scene.releaseRenderResources();
    return hiddenOnGlobe && surfacePreEpochPassed && inspectorPreEpochPassed && postEpochPassed;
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
