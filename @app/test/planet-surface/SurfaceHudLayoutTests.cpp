// 262 lines keep the ordered visibility, input and layout checks on a single live RmlUi document.
#include "GpuContractTests.hpp"

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

namespace {

[[nodiscard]] Rml::Vector2f topLeft(Rml::Element& element) {
    return element.GetAbsoluteOffset(Rml::BoxArea::Border);
}

[[nodiscard]] Rml::Vector2f bottomRight(Rml::Element& element) {
    return topLeft(element) + element.GetBox().GetSize(Rml::BoxArea::Border);
}

[[nodiscard]] Rml::Vector2f center(Rml::Element& element) {
    return 0.5f * (topLeft(element) + bottomRight(element));
}

} // namespace

bool verifySurfaceHudLayout(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr float pixelDensity = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2880, 1800, pixelDensity, "ui/planet-surface.rml") ||
        !inspector.initializePlanetSurfaceInspector()) {
        return false;
    }

    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context ? context->GetDocument(0) : nullptr;
    if (!document) {
        return false;
    }
    context->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1.0f);
    const auto element = [&](const char* identifier) {
        return document->GetElementById(identifier);
    };
    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = element(identifier);
        if (!button || !button->IsVisible(true)) {
            return false;
        }
        const auto point = center(*button) / pixelDensity;
        const bool pressed = inspector.processMouseButtonDown(point.x, point.y, 0);
        const bool released = inspector.processMouseButtonUp(point.x, point.y, 0);
        return pressed && released;
    };
    const auto layout = [&](const input::DesktopViewport& viewport, bool expectInlineClock) {
        inspector.resizeViewport(viewport.pixelWidth, viewport.pixelHeight, pixelDensity);
        context->Update();
        auto* toolbar = element("surface-time-controls");
        auto* clock = element("surface-clock");
        if (!toolbar || !clock || element("surface-inspect-toggle") != nullptr ||
            element("surface-lunar-phase") != nullptr) {
            return false;
        }
        const float row = center(*element("reset-time")).y;
        constexpr std::array buttons{"jump-one-day",   "jump-ten-days",       "jump-hundred-days",
                                     "jump-ten-years", "jump-thousand-years", "jump-hundred-thousand-years",
                                     "live-time",      "pause-time"};
        bool inlineControls = true;
        for (const char* identifier : buttons) {
            auto* button = element(identifier);
            inlineControls &= button && std::abs(center(*button).y - row) <= 1.0f;
        }
        const bool separated =
            topLeft(*clock).x >= bottomRight(*toolbar).x || topLeft(*clock).y >= bottomRight(*toolbar).y;
        const bool clockAlignedTop = !expectInlineClock || std::abs(topLeft(*clock).y - topLeft(*toolbar).y) <= 6.0f;
        const bool clockCentered = std::abs(center(*clock).x - static_cast<float>(viewport.pixelWidth) * 0.5f) <= 4.0f;
        if (!inlineControls || !separated || !clockAlignedTop || !clockCentered) {
            std::printf("[surface-hud-layout] %d px: inline=%d separated=%d topAligned=%d centered=%d toolbarY=%.1f "
                        "clockY=%.1f clockCenterX=%.1f\n",
                        viewport.windowWidth, inlineControls, separated, clockAlignedTop, clockCentered,
                        topLeft(*toolbar).y, topLeft(*clock).y, center(*clock).x);
        }
        return inlineControls && separated && clockAlignedTop && clockCentered;
    };

    constexpr input::DesktopViewport wideViewport{1440, 900, 2880, 1800};
    constexpr input::DesktopViewport compactViewport{800, 600, 1600, 1200};
    inspector.publishPlanetSurfaceOverlay(true, false, false, false, false);
    const bool wide = layout(wideViewport, true);
    const bool compact = layout(compactViewport, false);
    inspector.updateTelemetry({
        .isSimulationPaused = true,
        .worldElapsedSimulationClock = simulation::time::makeSimulationClock(100000.0 * orbit::secondsPerJulianYear),
    });
    inspector.publishPlanetSurfaceOverlay(false, true, false, false, false);
    context->Update();
    const bool quiet = !element("surface-inspector")->IsVisible(true) && !element("surface-shear-card") &&
                       !element("surface-planet-size")->IsVisible(true) &&
                       element("surface-crosshair")->IsVisible(true) &&
                       element("surface-clock-state")->GetInnerRML() == "Paused" &&
                       element("simulation-time")->GetInnerRML() == "100.00 ky";

    if (element("jump-one-day")->IsVisible(true) || element("finish-planet-generation")->IsVisible(true) ||
        element("reset-time")->IsVisible(true) || !element("live-time")->IsVisible(true) ||
        !element("pause-time")->IsVisible(true)) {
        return false;
    }
    inspector.publishPlanetSurfaceOverlay(true, false, false, false, false);
    context->Update();
    SDL_Event toggle{};
    toggle.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_F1};
    const bool hidden = handleHudVisibility(toggle, inspector) && !inspector.visible();
    toggle.key.repeat = true;
    const bool ignored = handleHudVisibility(toggle, inspector) && !inspector.visible();
    const bool inactive = !click("finish-planet-generation") && !inspector.consumePendingTimeControl();
    toggle.key.repeat = false;
    if (!hidden || !ignored || !inactive || !handleHudVisibility(toggle, inspector) || !inspector.visible() ||
        !click("finish-planet-generation")) {
        return false;
    }
    using Action = orbit::DesktopTimeControl::Action;
    const auto finishControl = inspector.consumePendingTimeControl();
    if (!finishControl || finishControl->action != Action::Jump ||
        finishControl->durationSeconds != simulation::chronology::planetGenerationEnd.epochSeconds) {
        return false;
    }

    const simulation::astronomy::PlanetaryAstronomyState sun{};
    inspector.publishSurfaceSolarClock({}, 0.0, sun);
    const bool calendarHidden = element("surface-geological-date")->GetInnerRML().empty() &&
                                element("surface-solar-calendar")->GetInnerRML().empty();
    inspector.publishSurfaceSolarClock(simulation::chronology::planetGenerationEnd, 0.0, sun);
    inspector.publishPlanetSurfaceOverlay(false, true, false, false, false, true);
    context->Update();
    if (element("reset-time")->IsVisible(true) || element("jump-one-year")->IsVisible(true) ||
        element("jump-one-hour")->IsVisible(true)) {
        return false;
    }
    inspector.publishPlanetSurfaceOverlay(true, false, false, false, false, true);
    context->Update();
    const bool calendarAtSolstice = element("surface-geological-date")->GetInnerRML() == "21 Dec 0000" &&
                                    element("surface-solar-calendar")->GetInnerRML() == "00:00:00" &&
                                    element("jump-one-year")->IsVisible(true) &&
                                    !element("finish-planet-generation")->IsVisible(true);
    engine::surfaceExplorer::SurfaceExplorer explorer;
    PlanetSurfaceInput controls{};
    SDL_Event key{};
    key.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_R};
    const auto reset = handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls, true);
    const auto clicked = click("reset-time") ? inspector.consumePendingTimeControl() : std::nullopt;
    if (!calendarHidden || !calendarAtSolstice || !reset || reset->action != Action::Reset || !clicked ||
        clicked->action != Action::Reset) {
        return false;
    }
    // A click queued just before closing the globe cannot reset surface play.
    if (!click("reset-time") || handlePlanetSurfaceInput({}, nullptr, inspector, explorer, controls, false) ||
        handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls, false)) {
        return false;
    }
    inspector.publishSurfaceSolarClock({}, 0.0, sun);
    inspector.publishPlanetSurfaceOverlay(false, true, false, false, false);

    controls.lookCaptured = true;
    key.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_4};
    const auto fromSurface = handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls, false);
    const auto fromGlobe = handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls, true);
    if (fromSurface || !fromGlobe || fromGlobe->action != Action::Jump ||
        fromGlobe->durationSeconds != orbit::secondsPerJulianYear) {
        return false;
    }
    key.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_I};
    static_cast<void>(handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls));
    const bool keyboard = inspector.takePlanetSurfaceInspectorVisibilityChange() == true;
    key.key.repeat = true;
    static_cast<void>(handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls));
    const bool repeatIgnored = !inspector.takePlanetSurfaceInspectorVisibilityChange();
    inspector.publishPlanetGenerationDiagnostics({.seed = 43U});
    inspector.publishPlanetSurfaceReadings({
        .playerDirection = {1.0, 0.0, 0.0},
        .cellIndex = 14U,
        .groundElevationMeters = -8.3125,
        .altitudeMeters = 10.0,
        .verticalMetersPerSecond = -2.0,
        .cruiseMetersPerSecond = 20.0,
        .flying = false,
        .visibleSurfaceChunks = 1234,
    });
    context->Update();
    const bool location = element("surface-inspector-location")->IsVisible(true) &&
                          element("planet-seed")->GetInnerRML() == "43" &&
                          element("surface-location")->GetInnerRML().find("0.000000° / ") != std::string::npos &&
                          element("surface-cell-index")->GetInnerRML() == "14" &&
                          element("surface-ground-elevation")->GetInnerRML() == "-8.3125 m" &&
                          element("surface-motion")->GetInnerRML() == "Falling" &&
                          element("surface-vertical-speed")->GetInnerRML() == "-2.00 m/s" &&
                          !element("surface-cruise-speed-row")->IsVisible(true) &&
                          element("surface-visible-chunks")->GetInnerRML() == "1234";

    using engine::camera::OrbitalDiagnosticOverlayMode;
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::minimumPlanetarySubdivisionLevel, simulation::planet::planetReferenceRadiusMeters);
    const auto map = render::world::buildPlanetSurfaceMap(grid, 1U, 1U, 1U);
    inspector.publishPlanetMap(true, OrbitalDiagnosticOverlayMode::CellArea, map, 0);
    inspector.publishPlanetSurfaceOverlay(true, false, false, true, false, false, 0.0,
                                          PlanetSessionStage::GenerationInspector,
                                          PlanetLaunchMode::GenerationInspector, 0.375);
    context->Update();
    const bool global = !element("planet-event-panel")->IsVisible(true) &&
                        element("surface-map-scale")->IsVisible(true) &&
                        !element("surface-crosshair")->IsVisible(true) &&
                        element("surface-clock-state")->GetInnerRML() == "Generating · 37.5%";
    const bool planetPressed = click("surface-inspect-planet");
    context->Update();
    const bool planetVisible = element("surface-inspector-planet")->IsVisible(true);
    if (!planetPressed || !planetVisible) {
        const auto* hover = context->GetHoverElement();
        std::printf("[surface-hud-layout] Planet tab input=%d page=%d hover=%s\n", planetPressed, planetVisible,
                    hover ? hover->GetId().c_str() : "[none]");
        return false;
    }
    auto* scroll = element("surface-inspector-scroll");
    const auto cursor = center(*scroll) / pixelDensity;
    SDL_Event wheel{};
    wheel.wheel = {.type = SDL_EVENT_MOUSE_WHEEL, .y = -2.0f, .mouse_x = cursor.x, .mouse_y = cursor.y};
    SurfaceNavigation navigation{.opened = true};
    const auto before = navigation.camera.orbitalDistanceUnits;
    const bool consumed = handleSurfaceNavigation(wheel, nullptr, compactViewport, inspector, navigation, controls,
                                                  explorer, simulation::planet::planetReferenceRadiusMeters);
    context->Update();
    const bool scrolling = consumed && navigation.camera.orbitalDistanceUnits == before &&
                           scroll->GetClientWidth() > 0.0f && scroll->GetClientHeight() > 0.0f &&
                           bottomRight(*element("surface-inspector")).y < compactViewport.pixelHeight;
    key.key.repeat = false;
    static_cast<void>(handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls));
    const bool closed = inspector.takePlanetSurfaceInspectorVisibilityChange() == false;
    context->Update();
    const bool closeKeepsMap =
        !element("surface-inspector")->IsVisible(true) && element("surface-map-layers")->IsVisible(true);
    const bool passed = wide && compact && quiet && keyboard && repeatIgnored && location && global && scrolling &&
                        closed && closeKeepsMap;
    std::printf(
        "[surface-hud-layout] %s | wide=%d compact=%d quiet=%d keyboard=%d location=%d map=%d scroll=%d close=%d\n",
        passed ? "PASS" : "FAIL", wide, compact, quiet, keyboard && repeatIgnored, location, global, scrolling,
        closed && closeKeepsMap);
    return passed;
}

} // namespace derivean::application::test
