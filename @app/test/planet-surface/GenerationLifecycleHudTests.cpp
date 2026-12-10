#include "GpuContractTests.hpp"

#include "planet-chronology/schema/GeologicalEon.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/PlanetSessionInputGuard.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {
namespace {

[[nodiscard]] Rml::Vector2f elementTopLeft(Rml::Element& element) {
    return element.GetAbsoluteOffset(Rml::BoxArea::Border);
}

[[nodiscard]] Rml::Vector2f elementBottomRight(Rml::Element& element) {
    return elementTopLeft(element) + element.GetBox().GetSize(Rml::BoxArea::Border);
}

[[nodiscard]] Rml::Vector2f elementCenter(Rml::Element& element) {
    return 0.5f * (elementTopLeft(element) + elementBottomRight(element));
}

[[nodiscard]] bool boxesSeparatedVertically(Rml::Element& upper, Rml::Element& lower) {
    return elementBottomRight(upper).y <= elementTopLeft(lower).y;
}

} // namespace

bool verifyGenerationLifecycleHud(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr float pixelDensity = 2.0f;
    constexpr input::DesktopViewport viewport{1440, 900, 2880, 1800};
    ui::DiagnosticHud hud;
    if (!hud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, pixelDensity, "ui/planet-surface.rml") ||
        !hud.initializePlanetSurfaceInspector() || !hud.initializePlanetLandingControls()) {
        return false;
    }

    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context ? context->GetDocument(0) : nullptr;
    if (!document) return false;
    const auto element = [&](const char* identifier) { return document->GetElementById(identifier); };
    const auto clickElement = [&](const char* identifier) {
        context->Update();
        auto* target = element(identifier);
        if (!target || !target->IsVisible(true)) return false;
        const auto point = elementCenter(*target) / pixelDensity;
        return hud.processMouseButtonDown(point.x, point.y, 0) && hud.processMouseButtonUp(point.x, point.y, 0);
    };

    // 1. Stage resolution across Player, automated MCP (hasLanded=true at t=0), and GenerationInspector.
    const bool stagesResolved =
        resolvePlanetSessionStage(PlanetLaunchMode::Player, false, false, true) == PlanetSessionStage::Generating &&
        resolvePlanetSessionStage(PlanetLaunchMode::Player, true, false, true) == PlanetSessionStage::ChooseLanding &&
        resolvePlanetSessionStage(PlanetLaunchMode::Player, false, true, false) == PlanetSessionStage::LivePlay &&
        resolvePlanetSessionStage(PlanetLaunchMode::Player, false, true, true) == PlanetSessionStage::WorldMap &&
        resolvePlanetSessionStage(PlanetLaunchMode::Player, true, true, false) == PlanetSessionStage::LivePlay &&
        resolvePlanetSessionStage(PlanetLaunchMode::Player, true, true, true) == PlanetSessionStage::WorldMap &&
        resolvePlanetSessionStage(PlanetLaunchMode::GenerationInspector, false, false, true) == PlanetSessionStage::GenerationInspector &&
        resolvePlanetSessionStage(PlanetLaunchMode::GenerationInspector, false, false, false) == PlanetSessionStage::LivePlay &&
        planetSessionStageName(PlanetSessionStage::ChooseLanding) == "choose_landing" &&
        planetSessionStageName(PlanetSessionStage::GenerationInspector) == "generation_inspector";

    // 2. Generating stage: globe locked, failure reveals error status + Retry button & unlocks R retry.
    PlanetGenerationDiagnosticsReading reading{};
    reading.launchMode = PlanetLaunchMode::Player;
    reading.sessionStage = PlanetSessionStage::Generating;
    reading.geologicalEon = simulation::chronology::GeologicalEon::Archean;
    reading.elapsedYears = 1.25e9;
    reading.generationProgressFraction = 1.25 / 4.5;
    reading.impactSeed = 42U;
    reading.navigationOpen = true;
    reading.computing = true;
    reading.benchmark = {145.0, 820.0, 6U};
    hud.publishPlanetSurfaceOverlay(true, false, false, true, false, false, 0.0,
        PlanetSessionStage::Generating, PlanetLaunchMode::Player);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    SurfaceNavigation navigation{.sessionStage = PlanetSessionStage::Generating, .opened = true};
    PlanetSurfaceInput controls{};
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    SDL_Event tabKey{};
    tabKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_TAB};
    SDL_Event escapeKey{};
    escapeKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_ESCAPE};
    SDL_Event resetKey{};
    resetKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_R};
    SDL_Event centerDown{};
    centerDown.button = {.type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT, .x = 720.0f, .y = 450.0f};
    SDL_Event centerUp{};
    centerUp.button = {.type = SDL_EVENT_MOUSE_BUTTON_UP, .button = SDL_BUTTON_LEFT, .x = 720.0f, .y = 450.0f};
    constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;
    static_cast<void>(handleSurfaceNavigation(tabKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(escapeKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(centerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(centerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));

    reading.computing = false;
    reading.failed = true;
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    const bool retryClicked = clickElement("retry-planet-generation");
    const bool retryRequested = hud.takeRetryGenerationRequested();
    const bool generatingAndFailureRecoveryValid = navigation.opened && !navigation.pickedSurfaceDirection.has_value() &&
        isKeyBlockedByGlobeLock(resetKey, PlanetSessionStage::Generating, true, false) &&
        !isKeyBlockedByGlobeLock(resetKey, PlanetSessionStage::Generating, true, true) &&
        !isKeyBlockedByGlobeLock(escapeKey, PlanetSessionStage::LivePlay, false, false) &&
        element("generation-loading-section")->IsVisible(true) &&
        !element("choose-landing-section")->IsVisible(true) &&
        !element("surface-time-controls")->IsVisible(true) &&
        !element("surface-clock")->IsVisible(true) &&
        element("generation-banner-eon")->GetInnerRML() == "Archean" &&
        element("retry-planet-generation")->IsVisible(true) &&
        retryClicked && retryRequested;

    // 3. ChooseLanding: globe click previews site; clicking banner text does NOT fall through; legend does NOT overlap banner.
    reading.sessionStage = PlanetSessionStage::ChooseLanding;
    reading.geologicalEon = simulation::chronology::GeologicalEon::Phanerozoic;
    reading.elapsedYears = 4.5e9;
    reading.generationProgressFraction = 1.0;
    reading.computing = false;
    reading.failed = false;
    reading.probedCell = {
        {1.0, 0.0, 0.0}, 7U, 12.5, -45.25, 288.4, 4200.0, -152.5, 36000.0, true,
    };
    const render::world::PlanetSurfaceMap map{};
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::LidLoad, map, 7U);
    hud.publishPlanetSurfaceOverlay(true, false, false, false, false, true, 0.0,
        PlanetSessionStage::ChooseLanding, PlanetLaunchMode::Player);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    navigation.sessionStage = PlanetSessionStage::ChooseLanding;
    static_cast<void>(handleSurfaceNavigation(tabKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const auto bannerTextPoint = elementCenter(*element("landing-site-coordinates")) / pixelDensity;
    SDL_Event bannerDown{};
    bannerDown.button = {.type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT, .x = bannerTextPoint.x, .y = bannerTextPoint.y};
    SDL_Event bannerUp{};
    bannerUp.button = {.type = SDL_EVENT_MOUSE_BUTTON_UP, .button = SDL_BUTTON_LEFT, .x = bannerTextPoint.x, .y = bannerTextPoint.y};
    static_cast<void>(handleSurfaceNavigation(bannerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(bannerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool bannerSwallowedClick = !navigation.pickedSurfaceDirection.has_value();

    static_cast<void>(handleSurfaceNavigation(centerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(centerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool singleClickStaysOnGlobe = navigation.opened && navigation.pickedSurfaceDirection.has_value() &&
        !navigation.landingConfirmedByAction;
    SDL_Event doubleClickDown = centerDown;
    SDL_Event doubleClickUp = centerUp;
    doubleClickDown.button.clicks = 2U;
    doubleClickUp.button.clicks = 2U;
    static_cast<void>(handleSurfaceNavigation(doubleClickDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(doubleClickUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool doubleClickConfirmedLanding = navigation.landingConfirmedByAction;
    navigation.landingConfirmedByAction = false;
    const bool legendAboveBanner = boxesSeparatedVertically(*element("surface-map-scale"), *element("planet-generation-banner"));
    const bool clickedConfirm = clickElement("confirm-landing-site");
    const bool confirmedLanding = hud.takeLandingConfirmationRequested();
    const bool chooseLandingValid = singleClickStaysOnGlobe && doubleClickConfirmedLanding && bannerSwallowedClick &&
        legendAboveBanner && element("choose-landing-section")->IsVisible(true) &&
        !element("generation-loading-section")->IsVisible(true) &&
        element("landing-site-solar-time")->GetInnerRML() == "10:00:00" &&
        clickedConfirm && confirmedLanding;

    // 3b. WorldMap: single-click previews destination without closing map; double-click teleports and closes map.
    SurfaceNavigation worldMapNavigation{.sessionStage = PlanetSessionStage::WorldMap, .opened = true};
    static_cast<void>(handleSurfaceNavigation(centerDown, nullptr, viewport, hud, worldMapNavigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(centerUp, nullptr, viewport, hud, worldMapNavigation, controls, explorer, radiusMeters));
    const bool worldMapSingleClickPreviews = worldMapNavigation.opened && worldMapNavigation.pickedSurfaceDirection.has_value();
    static_cast<void>(handleSurfaceNavigation(doubleClickDown, nullptr, viewport, hud, worldMapNavigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(doubleClickUp, nullptr, viewport, hud, worldMapNavigation, controls, explorer, radiusMeters));
    const bool worldMapDoubleClickTeleports = !worldMapNavigation.opened && !worldMapNavigation.pickedSurfaceDirection.has_value();

    // 4. GenerationInspector: geological jumps persist in 3D view; probe button hides in 3D; Tab clears stale pick.
    reading.launchMode = PlanetLaunchMode::GenerationInspector;
    reading.sessionStage = PlanetSessionStage::GenerationInspector;
    reading.navigationOpen = true;
    reading.conservationLedger = {
        .radiatedEnergyJoules = 1.0e32,
        .absorbedSolarEnergyJoules = 2.5e31,
        .storedEnergyLossJoules = 7.5e31,
        .energyBalanceResidualJoules = 0.0,
        .relativeEnergyBalanceResidual = 0.0,
        .minimumSurfaceTemperatureKelvin = 270.0,
        .maximumSurfaceTemperatureKelvin = 310.0,
        .areaWeightedMeanSurfaceTemperatureKelvin = 288.5,
        .solidLidVolumeChangeCubicMeters = -1.2e16,
        .energyBalanceWithinTolerance = true,
    };
    hud.togglePlanetSurfaceInspector();
    hud.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.0,
        PlanetSessionStage::GenerationInspector, PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    navigation.sessionStage = PlanetSessionStage::GenerationInspector;
    navigation.pickedSurfaceDirection.reset();
    static_cast<void>(handleSurfaceNavigation(centerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(centerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool pickedInInspector = navigation.pickedSurfaceDirection.has_value();
    const bool inspectorClickJump = clickElement("jump-ten-million-years");
    const auto inspectorTimeControl = hud.consumePendingTimeControl();
    static_cast<void>(handleSurfaceNavigation(tabKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool tabClearedStalePick = !navigation.opened && !navigation.pickedSurfaceDirection.has_value();
    reading.navigationOpen = false;
    reading.sessionStage = PlanetSessionStage::LivePlay;
    hud.publishPlanetSurfaceOverlay(false, false, false, false, false, false, 0.0,
        PlanetSessionStage::LivePlay, PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    const bool inspectorValid = pickedInInspector && tabClearedStalePick &&
        !element("planet-generation-banner")->IsVisible(true) &&
        element("surface-cell-probe")->IsVisible(true) &&
        element("surface-conservation-ledger")->IsVisible(true) &&
        !element("probe-enter-surface")->IsVisible(true) &&
        element("jump-hundred-years")->IsVisible(true) &&
        element("jump-ten-thousand-years")->IsVisible(true) &&
        element("jump-million-years")->IsVisible(true) &&
        element("jump-five-hundred-million-years")->IsVisible(true) &&
        !element("jump-one-hour")->IsVisible(true) &&
        element("probe-cell-region")->GetInnerRML() == "7" &&
        element("benchmark-step-count")->GetInnerRML() == "6" &&
        inspectorClickJump && inspectorTimeControl &&
        inspectorTimeControl->action == orbit::DesktopTimeControl::Action::Jump;

    const bool passed = stagesResolved && generatingAndFailureRecoveryValid && chooseLandingValid &&
        worldMapSingleClickPreviews && worldMapDoubleClickTeleports && inspectorValid;
    std::printf("[generation-lifecycle] %s | stages=%d generating=%d chooseLanding=%d worldMap=%d inspector=%d\n",
        passed ? "PASS" : "FAIL", stagesResolved, generatingAndFailureRecoveryValid, chooseLandingValid,
        worldMapSingleClickPreviews && worldMapDoubleClickTeleports, inspectorValid);
    return passed;
}

} // namespace derivean::application::test
