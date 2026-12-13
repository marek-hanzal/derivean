// 279 lines keep the ordered generation, failure recovery and landing checks on one live RmlUi document.
#include "GenerationInspectorOverlayChecks.hpp"
#include "GenerationResumeChecks.hpp"
#include "GpuContractTests.hpp"

#include "SurfaceTestGrid.hpp"
#include "planet-chronology/schema/GeologicalEon.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/PlanetSessionInputGuard.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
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
    if (!hud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, pixelDensity,
                        "ui/planet-surface.rml") ||
        !hud.initializePlanetSurfaceInspector() || !hud.initializePlanetLandingControls() ||
        !hud.initializePlanetGridControls() || !hud.initializePlanetSeedControls()) {
        return false;
    }

    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context ? context->GetDocument(0) : nullptr;
    if (!document) {
        return false;
    }
    const auto element = [&](const char* identifier) {
        return document->GetElementById(identifier);
    };
    const auto clickElement = [&](const char* identifier) {
        context->Update();
        auto* target = element(identifier);
        if (!target || !target->IsVisible(true)) {
            return false;
        }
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
        resolvePlanetSessionStage(PlanetLaunchMode::GenerationInspector, false, false, true) ==
            PlanetSessionStage::GenerationInspector &&
        resolvePlanetSessionStage(PlanetLaunchMode::GenerationInspector, false, false, false) ==
            PlanetSessionStage::LivePlay &&
        planetSessionStageName(PlanetSessionStage::ChooseLanding) == "choose_landing" &&
        planetSessionStageName(PlanetSessionStage::GenerationInspector) == "generation_inspector";

    // 2. Generating stage: globe locked, failure reveals error status + Retry button & unlocks R retry.
    PlanetGenerationDiagnosticsReading reading{};
    reading.launchMode = PlanetLaunchMode::Player;
    reading.sessionStage = PlanetSessionStage::Generating;
    reading.geologicalEon = simulation::chronology::GeologicalEon::Archean;
    reading.elapsedYears = 1.25e9;
    reading.generationProgressFraction = 1.25 / 4.568;
    reading.pendingStepProgressFraction = 0.625;
    reading.seed = 42U;
    reading.navigationOpen = true;
    reading.timelineIdle = false;
    reading.benchmark = {145.0, 820.0, 6U};
    hud.publishPlanetSurfaceOverlay(true, false, false, true, false, false, 0.0, PlanetSessionStage::Generating,
                                    PlanetLaunchMode::Player);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    auto* fill = element("generation-progress-fill");
    const auto fillSize = fill->GetBox().GetSize();
    const auto trackSize = fill->GetParentNode()->GetBox().GetSize();
    // Allow one device pixel of rounding for the fractional width.
    const bool visibleProgress =
        trackSize.y > 0 && fillSize.y == trackSize.y && std::abs(fillSize.x - 0.625f * trackSize.x) <= 1.0f;
    if (!visibleProgress) {
        std::fprintf(stderr, "[generation-lifecycle] At 62.5%% fill %.2f x %.2f px on %.2f x %.2f px track\n",
                     fillSize.x, fillSize.y, trackSize.x, trackSize.y);
    }
    const bool showsStepProgress = visibleProgress &&
                                   element("generation-banner-progress")->GetInnerRML() == "Step 62.5%" &&
                                   element("generation-banner-age")->GetInnerRML() == "1.250 billion years";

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
    constexpr double radiusMeters = simulation::planet::planetReferenceRadiusMeters;
    static_cast<void>(
        handleSurfaceNavigation(tabKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(escapeKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(centerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(centerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));

    reading.pendingStepProgressFraction.reset();
    PlanetSurfaceSessionState betweenPulses;
    betweenPulses.runningClock = true;
    reading.timelineIdle = isPlanetTimelineIdle(betweenPulses);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    const bool runningValid = !element("continue-planet-generation")->IsVisible(true) &&
                              element("generation-banner-status")->GetInnerRML().find("paused") == std::string::npos;
    betweenPulses.runningClock = false;
    reading.timelineIdle = isPlanetTimelineIdle(betweenPulses);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    const auto resumePoint = elementCenter(*element("continue-planet-generation")) / pixelDensity;
    const bool resumeValid = verifyPausedGeneration(hud, viewport, resumePoint.x, resumePoint.y) &&
                             element("continue-planet-generation")->GetInnerRML() == "Finish generation";
    reading.failed = true;
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();
    const bool retryClicked = clickElement("continue-planet-generation");
    const bool retryRequested = hud.takeContinueGenerationRequested();
    const bool generatingAndFailureRecoveryValid =
        runningValid && resumeValid && showsStepProgress &&
        element("generation-banner-progress")->GetInnerRML() == "Age 27.4%" && navigation.opened &&
        !navigation.pickedSurfaceDirection.has_value() &&
        isKeyBlockedByGlobeLock(resetKey, PlanetSessionStage::Generating, true, false) &&
        !isKeyBlockedByGlobeLock(resetKey, PlanetSessionStage::Generating, true, true) &&
        !isKeyBlockedByGlobeLock(escapeKey, PlanetSessionStage::LivePlay, false, false) &&
        element("generation-loading-section")->IsVisible(true) && !element("choose-landing-section")->IsVisible(true) &&
        !element("surface-time-controls")->IsVisible(true) && !element("surface-clock")->IsVisible(true) &&
        element("generation-banner-eon")->GetInnerRML() == "Archean" &&
        element("continue-planet-generation")->IsVisible(true) && retryClicked && retryRequested &&
        element("continue-planet-generation")->GetInnerRML() == "Retry generation";

    // 3. ChooseLanding: globe click previews site; clicking banner text does NOT fall through; legend does NOT overlap
    // banner.
    reading.sessionStage = PlanetSessionStage::ChooseLanding;
    reading.geologicalEon = simulation::chronology::GeologicalEon::Phanerozoic;
    reading.elapsedYears = 4.568e9;
    reading.generationProgressFraction = 1.0;
    reading.timelineIdle = true;
    reading.failed = false;
    const auto grid = buildSurfaceTestGrid(radiusMeters);
    reading.probedCell = {
        .unitDirection = {1.0, 0.0, 0.0},
        .gridCellIndex = 1234U,
        .gridTotalCellCount = grid->totalCellCount,
        .gridCellAreaSquareKilometers = grid->cellAreasSquareMeters[1234] * 1.0e-6,
        .latitudeDegrees = 12.5,
        .longitudeDegrees = -45.25,
        .localSolarSecondOfDay = 36000.0,
        .hasLocalSolarTime = true,
    };
    const auto map = render::world::buildPlanetSurfaceMap(grid, 1U, 1U, 1U);
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::CellArea, map, 1234U);
    hud.publishPlanetSurfaceOverlay(true, false, false, false, false, true, 0.0, PlanetSessionStage::ChooseLanding,
                                    PlanetLaunchMode::Player);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    navigation.sessionStage = PlanetSessionStage::ChooseLanding;
    static_cast<void>(
        handleSurfaceNavigation(tabKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const auto bannerTextPoint = elementCenter(*element("landing-site-coordinates")) / pixelDensity;
    SDL_Event bannerDown{};
    bannerDown.button = {
        .type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT, .x = bannerTextPoint.x, .y = bannerTextPoint.y};
    SDL_Event bannerUp{};
    bannerUp.button = {
        .type = SDL_EVENT_MOUSE_BUTTON_UP, .button = SDL_BUTTON_LEFT, .x = bannerTextPoint.x, .y = bannerTextPoint.y};
    static_cast<void>(
        handleSurfaceNavigation(bannerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(bannerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool bannerSwallowedClick = !navigation.pickedSurfaceDirection.has_value();

    static_cast<void>(
        handleSurfaceNavigation(centerDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(centerUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool singleClickStaysOnGlobe =
        navigation.opened && navigation.pickedSurfaceDirection.has_value() && !navigation.landingConfirmedByAction;
    SDL_Event doubleClickDown = centerDown;
    SDL_Event doubleClickUp = centerUp;
    doubleClickDown.button.clicks = 2U;
    doubleClickUp.button.clicks = 2U;
    static_cast<void>(
        handleSurfaceNavigation(doubleClickDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(
        handleSurfaceNavigation(doubleClickUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool doubleClickConfirmedLanding = navigation.landingConfirmedByAction;
    navigation.landingConfirmedByAction = false;
    const bool legendAboveBanner =
        element("surface-map-scale")->IsVisible(true) &&
        boxesSeparatedVertically(*element("surface-map-scale"), *element("planet-generation-banner"));
    const bool landHereButtonRemoved = element("confirm-landing-site") == nullptr;
    const bool playerAreaLayerVisible =
        element("overlay-cell-area")->IsVisible(true) && !element("planet-grid-panel")->IsVisible(true);
    const bool chooseLandingValid = singleClickStaysOnGlobe && doubleClickConfirmedLanding && bannerSwallowedClick &&
                                    legendAboveBanner && landHereButtonRemoved && playerAreaLayerVisible &&
                                    element("choose-landing-section")->IsVisible(true) &&
                                    !element("generation-loading-section")->IsVisible(true) &&
                                    element("landing-site-solar-time")->GetInnerRML() == "10:00:00";

    // 3b. WorldMap: single-click previews destination without closing map; double-click teleports and closes map.
    SurfaceNavigation worldMapNavigation{.sessionStage = PlanetSessionStage::WorldMap, .opened = true};
    static_cast<void>(handleSurfaceNavigation(centerDown, nullptr, viewport, hud, worldMapNavigation, controls,
                                              explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(centerUp, nullptr, viewport, hud, worldMapNavigation, controls, explorer,
                                              radiusMeters));
    const bool worldMapSingleClickPreviews =
        worldMapNavigation.opened && worldMapNavigation.pickedSurfaceDirection.has_value();
    static_cast<void>(handleSurfaceNavigation(doubleClickDown, nullptr, viewport, hud, worldMapNavigation, controls,
                                              explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(doubleClickUp, nullptr, viewport, hud, worldMapNavigation, controls,
                                              explorer, radiusMeters));
    bool landed = false;
    SurfaceTeleport teleport;
    if (worldMapNavigation.landingConfirmedByAction) {
        confirmPlanetLandingAtSite(nullptr, hud, worldMapNavigation, controls, teleport, explorer, radiusMeters,
                                   landed);
    }
    const bool worldMapDoubleClickTeleports =
        landed && !worldMapNavigation.opened && !worldMapNavigation.pickedSurfaceDirection.has_value();

    // 4. GenerationInspector inputs, cell selection and navigation.
    const bool inspectorValid = verifyGenerationInspectorOverlayAndDiagnostics(
        hud, context, viewport, pixelDensity, reading, navigation, controls, explorer, tabKey, centerDown, centerUp,
        element, clickElement, elementCenter, boxesSeparatedVertically);

    const bool passed = stagesResolved && generatingAndFailureRecoveryValid && chooseLandingValid &&
                        worldMapSingleClickPreviews && worldMapDoubleClickTeleports && inspectorValid;
    std::printf("[generation-lifecycle] %s | stages=%d generating=%d chooseLanding=%d worldMap=%d inspector=%d\n",
                passed ? "PASS" : "FAIL", stagesResolved, generatingAndFailureRecoveryValid, chooseLandingValid,
                worldMapSingleClickPreviews && worldMapDoubleClickTeleports, inspectorValid);
    return passed;
}

} // namespace derivean::application::test
