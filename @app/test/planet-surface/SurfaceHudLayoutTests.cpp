#include "GpuContractTests.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-inspector/schema/PlanetSurfaceInspectorReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "post-impact-melt-transfer/fn/BuildPostImpactMeltTransferGeometry.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet-initial-state/schema/PostImpactPlanetOrigin.hpp"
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
    const auto meltGeometry = simulation::postImpact::buildPostImpactMeltTransferGeometry();
    if (!meltGeometry) return false;
    simulation::postImpact::PostImpactMeltTransferTrial meltTrial{*meltGeometry};
    std::optional<simulation::postImpact::PostImpactCoveredMeltFlow> coveredMeltFlow;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2880, 1800, pixelDensity, "ui/planet-surface.rml") ||
        !inspector.initializePlanetSurfaceInspector() || !inspector.initializePlanetMeltTransferControls(meltTrial) ||
        !inspector.initializePlanetCoveredMeltControls(coveredMeltFlow)) return false;

    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context ? context->GetDocument(0) : nullptr;
    if (!document) return false;
    context->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1.0f);
    const auto element = [&](const char* identifier) {
        return document->GetElementById(identifier);
    };
    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = element(identifier);
        if (!button || !button->IsVisible(true)) return false;
        const auto point = center(*button) / pixelDensity;
        const bool pressed = inspector.processMouseButtonDown(point.x, point.y, 0);
        const bool released = inspector.processMouseButtonUp(point.x, point.y, 0);
        return pressed && released;
    };
    const auto layout = [&](const input::DesktopViewport& viewport) {
        inspector.resizeViewport(viewport.pixelWidth, viewport.pixelHeight, pixelDensity);
        context->Update();
        auto* toolbar = element("surface-time-controls");
        auto* clock = element("surface-clock");
        const auto* expected = element("surface-inspect-toggle");
        if (!toolbar || !clock || !expected) return false;
        const float row = center(*element("reset-time")).y;
        constexpr std::array buttons{"jump-one-day", "jump-ten-days", "jump-hundred-days", "jump-ten-years",
            "jump-thousand-years", "jump-hundred-thousand-years", "live-time", "pause-time"};
        bool inlineControls = true;
        for (const char* identifier : buttons) {
            auto* button = element(identifier);
            inlineControls &= button && std::abs(center(*button).y - row) <= 1.0f;
        }
        const bool centered = std::abs(center(*clock).x - 0.5f * static_cast<float>(viewport.pixelWidth)) < 1.0f;
        const bool separated = topLeft(*clock).x >= bottomRight(*toolbar).x || topLeft(*clock).y >= bottomRight(*toolbar).y;
        const bool actionFits = bottomRight(*toolbar).x <= topLeft(*element("surface-inspect-toggle")).x;
        if (!inlineControls || !centered || !separated || !actionFits) {
            std::printf("[surface-hud-layout] %d px: inline=%d centered=%d separated=%d action=%d clock center=%.1f\n",
                viewport.windowWidth, inlineControls, centered, separated, actionFits, center(*clock).x);
        }
        return inlineControls && centered && separated && actionFits;
    };

    constexpr input::DesktopViewport wideViewport{1440, 900, 2880, 1800};
    constexpr input::DesktopViewport compactViewport{800, 600, 1600, 1200};
    const bool wide = layout(wideViewport);
    const bool compact = layout(compactViewport);
    inspector.updateTelemetry({
        .isSimulationPaused = true,
        .worldElapsedSimulationClock = simulation::time::makeSimulationClock(100000.0 * orbit::secondsPerJulianYear),
    });
    inspector.publishPlanetSurfaceOverlay(false, true, false, false, false);
    context->Update();
    const bool quiet = !element("surface-inspector")->IsVisible(true) && !element("surface-shear-card")->IsVisible(true) &&
        !element("surface-planet-size")->IsVisible(true) && element("surface-crosshair")->IsVisible(true) &&
        element("surface-clock-state")->GetInnerRML() == "Paused" && element("simulation-time")->GetInnerRML() == "100.00 ky";

    if (!click("finish-planet-generation")) return false;
    const auto finishControl = inspector.consumePendingTimeControl();
    if (!finishControl || finishControl->action != orbit::DesktopTimeControl::Action::Jump ||
        finishControl->durationSeconds != simulation::chronology::planetGenerationEnd.epochSeconds) return false;

    const simulation::astronomy::PlanetaryAstronomyState sun{};
    inspector.publishSurfaceSolarClock({}, 0.0, sun);
    const bool calendarHidden = element("surface-geological-date")->GetInnerRML().empty() &&
        element("surface-solar-calendar")->GetInnerRML().empty();
    inspector.publishSurfaceSolarClock(simulation::chronology::planetGenerationEnd, 0.0, sun);
    inspector.publishPlanetSurfaceOverlay(false, true, false, false, false, true);
    context->Update();
    const bool calendarAtSolstice = element("surface-geological-date")->GetInnerRML() == "21 Dec 0000" &&
        element("surface-solar-calendar")->GetInnerRML() == "00:00:00" &&
        element("jump-one-year")->IsVisible(true) && !element("finish-planet-generation")->IsVisible(true);
    if (!calendarHidden || !calendarAtSolstice) return false;
    inspector.publishSurfaceSolarClock({}, 0.0, sun);
    inspector.publishPlanetSurfaceOverlay(false, true, false, false, false);

    engine::surfaceExplorer::SurfaceExplorer explorer;
    PlanetSurfaceInput controls{.lookCaptured = true};
    SDL_Event key{};
    key.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_I};
    static_cast<void>(handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls));
    const bool keyboard = inspector.takePlanetSurfaceInspectorVisibilityChange() == true;
    key.key.repeat = true;
    static_cast<void>(handlePlanetSurfaceInput(key, nullptr, inspector, explorer, controls));
    const bool repeatIgnored = !inspector.takePlanetSurfaceInspectorVisibilityChange();
    inspector.publishPostImpactPlanetOrigin({43, 3757.0, 4243.0});
    inspector.publishPlanetSurfaceReadings({
        .playerDirection = {1.0, 0.0, 0.0}, .regionIndex = 14, .regionalTemperatureKelvin = 123.0,
        .regionalSolidDepthMeters = 0.25, .groundElevationMeters = -8.3125, .altitudeMeters = 10.0,
        .verticalMetersPerSecond = -2.0, .cruiseMetersPerSecond = 20.0, .flying = false, .visibleSurfaceChunks = 1234,
    });
    context->Update();
    const bool location = element("surface-inspector-location")->IsVisible(true) &&
        element("impact-seed")->GetInnerRML() == "43" &&
        element("surface-location")->GetInnerRML().find("0.000000° / ") != std::string::npos &&
        element("surface-region")->GetInnerRML() == "14" &&
        element("surface-solid-depth")->GetInnerRML() == "25.00 cm" &&
        element("surface-ground-elevation")->GetInnerRML() == "-8.3125 m" &&
        element("surface-motion")->GetInnerRML() == "Falling" &&
        element("surface-vertical-speed")->GetInnerRML() == "-2.00 m/s" &&
        !element("surface-cruise-speed-row")->IsVisible(true) &&
        element("surface-visible-chunks")->GetInnerRML() == "1234";

    using engine::camera::OrbitalDiagnosticOverlayMode;
    const render::world::PlanetSurfaceMap map{};
    inspector.publishPlanetMap(true, OrbitalDiagnosticOverlayMode::ThermalState, map, 0);
    inspector.publishPlanetSurfaceOverlay(true, false, false, true, false);
    context->Update();
    const bool global = element("planet-event-panel")->IsVisible(true) && element("surface-map-scale")->IsVisible(true) &&
        !element("surface-crosshair")->IsVisible(true) && element("surface-clock-state")->GetInnerRML() == "Generating";
    if (!click("surface-inspect-experiments")) return false;
    const bool coveredUnavailable = element("covered-melt-load")->HasAttribute("disabled");
    inspector.planetCoveredMeltControls().setLayer(simulation::postImpact::PostImpactCoveredMeltLayer{
        .edgeIndex = 5, .regions = {2, 4}, .shallowDepthMeters = 200, .deepDepthMeters = 210, .crossSectionSquareMeters = 20,
        .centerDistanceMeters = 100, .referenceDensityKilogramsPerCubicMeter = 4000, .referencePressurePascals = 1e9,
        .massesKilograms = {1e7, 2e7}, .enthalpiesJoules = {2e13, 6e13}});
    bool queuedRelease = false;
    inspector.planetCoveredMeltControls().setApply([&queuedRelease]() -> const char* {
        queuedRelease = true;
        return nullptr;
    });
    const bool coveredMelt = coveredUnavailable && click("covered-melt-load") && coveredMeltFlow &&
        coveredMeltFlow->accepted.pressureDifferencePascals > 0.0 && click("covered-melt-advance") &&
        coveredMeltFlow->accepted.transferredEnthalpyJoules > 0.0 && !element("covered-melt-enthalpy")->GetInnerRML().empty() &&
        click("covered-melt-apply") && queuedRelease;
    auto* scroll = element("surface-inspector-scroll");
    scroll->SetScrollTop(topLeft(*element("melt-transfer-raised")).y - topLeft(*scroll).y - 24.0f);
    const bool raised = click("melt-transfer-raised") && meltTrial.raised && meltTrial.accepted.elapsedSeconds == 0.0 &&
        meltTrial.accepted.pressureDropPascals > 0.0 && element("melt-transfer-profile")->GetNumChildren() == 2;
    const bool flowed = click("melt-transfer-advance") && meltTrial.accepted.faceVelocityMetersPerSecond > 0.0 &&
        element("melt-transfer-levels")->GetInnerRML() == "+0.00 / +0.00 m";
    const bool meltTransfer = raised && flowed && click("melt-transfer-equal") && !meltTrial.raised &&
        meltTrial.accepted.elapsedSeconds == 0.0 && meltTrial.accepted.pressureDropPascals == 0.0;
    context->Update();
    scroll->SetScrollTop(0.0f);
    context->Update();
    const auto cursor = center(*scroll) / pixelDensity;
    SDL_Event wheel{};
    wheel.wheel = {.type = SDL_EVENT_MOUSE_WHEEL, .y = -2.0f, .mouse_x = cursor.x, .mouse_y = cursor.y};
    SurfaceNavigation navigation{.opened = true};
    const auto before = navigation.camera.orbitalDistanceUnits;
    const bool consumed = handleSurfaceNavigation(wheel, nullptr, compactViewport, inspector, navigation, controls,
        explorer, simulation::postImpact::surfaceRadiusMeters);
    context->Update();
    const bool scrolling = consumed && navigation.camera.orbitalDistanceUnits == before &&
        scroll->GetClientWidth() > 0.0f && scroll->GetClientHeight() > 0.0f &&
        scroll->GetScrollHeight() > scroll->GetClientHeight() && scroll->GetScrollTop() > 0.0f &&
        bottomRight(*element("surface-inspector")).y < compactViewport.pixelHeight;
    const bool closed = click("surface-inspect-toggle") && inspector.takePlanetSurfaceInspectorVisibilityChange() == false;
    context->Update();
    const bool closeKeepsMap = !element("surface-inspector")->IsVisible(true) && element("surface-map-layers")->IsVisible(true);
    const bool passed = wide && compact && quiet && keyboard && repeatIgnored && location && global && scrolling && meltTransfer &&
        coveredMelt && closed && closeKeepsMap;
    std::printf("[surface-hud-layout] %s | wide=%d compact=%d quiet=%d keyboard=%d location=%d map=%d scroll=%d close=%d melt=%d covered=%d\n",
        passed ? "PASS" : "FAIL", wide, compact, quiet, keyboard && repeatIgnored, location, global, scrolling, closed && closeKeepsMap,
        meltTransfer, coveredMelt);
    return passed;
}

} // namespace derivean::application::test
