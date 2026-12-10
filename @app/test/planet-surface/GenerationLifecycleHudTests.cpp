// 482 lines. Cohesive desktop HUD lifecycle, input isolation, cell probe invariance, secular thermal diagnostics, and SCVT grid control verification suite.
#include "GpuContractTests.hpp"

#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "planet-chronology/schema/GeologicalEon.hpp"
#include "planet-generation-inspector/schema/PlanetGenerationDiagnosticsReading.hpp"
#include "planet-session/fn/BuildProbedPlanetCell.hpp"
#include "planet-session/fn/PlanetSessionInputGuard.hpp"
#include "planet-session/fn/PlanetSessionStageName.hpp"
#include "planet-session/fn/ResolvePlanetSessionStage.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"
#include "planet-surface-map/fn/BuildProjectedPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>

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
        !hud.initializePlanetSurfaceInspector() || !hud.initializePlanetLandingControls() ||
        !hud.initializePlanetGridControls()) {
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
        .unitDirection = {1.0, 0.0, 0.0},
        .regionIndex = 7U,
        .gridCellIndex = 1234U,
        .gridTotalCellCount = 2562U,
        .gridPolygonSideCount = 6U,
        .gridCellAreaSquareKilometers = 199050.0,
        .latitudeDegrees = 12.5,
        .longitudeDegrees = -45.25,
        .surfaceTemperatureKelvin = 288.4,
        .solidDepthMeters = 4200.0,
        .elevationMeters = -152.5,
        .localSolarSecondOfDay = 36000.0,
        .hasLocalSolarTime = true,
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
    const bool landHereButtonRemoved = element("confirm-landing-site") == nullptr;
    const bool chooseLandingValid = singleClickStaysOnGlobe && doubleClickConfirmedLanding && bannerSwallowedClick &&
        legendAboveBanner && landHereButtonRemoved && element("choose-landing-section")->IsVisible(true) &&
        !element("generation-loading-section")->IsVisible(true) &&
        element("landing-site-solar-time")->GetInnerRML() == "10:00:00";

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
    reading.secularThermal = SecularThermalDiagnosticsReading{
        .meanMantlePotentialTemperatureKelvin = 1580.1,
        .meanLowerMantlePotentialTemperatureKelvin = 1625.0,
        .mantlePotentialTemperatureContrastKelvin = 221.4,
        .meanSurfaceTemperatureKelvin = 274.5,
        .meanGeothermalHeatFluxWattsPerSquareMeter = 0.0792,
        .totalGeothermalPowerWatts = 40.4e12,
        .meanMantleMeltFraction = 0.0,
        .radiogenicPowerWatts = 21.2e12,
        .coreMantleBoundaryTemperatureKelvin = 3935.8,
        .coreMantleBoundaryTotalPowerWatts = 12.2e12,
        .innerCoreRadiusMeters = 1218100.0,
        .solarConstantWattsPerSquareMeter = 1352.9,
        .rootMeanSquareMantleSpeedMetersPerSecond = 5.0e-10,
        .maximumMantleSpeedMetersPerSecond = 1.0e-9,
        .maximumMantleUpwellingVelocityMetersPerSecond = 1.4e-9,
        .maximumMantleDownwellingVelocityMetersPerSecond = 4.0e-10,
        .upwellingAreaFraction = 0.31,
        .activePlumeCount = 14U,
        .relativeEnergyBalanceResidual = 1.5e-15,
        .energyBalanceWithinTolerance = true,
        .isMagmaOceanLockedUp = true,
        .magmaOceanLockupAgeYears = 0.91e6,
        .innerCoreNucleationAgeYears = 3.29e9,
        .completedSubstepCount = 1071U,
        .probedMantlePotentialTemperatureKelvin = 1584.2,
        .probedLowerMantlePotentialTemperatureKelvin = 1628.0,
        .probedGeothermalHeatFluxWattsPerSquareMeter = 0.0815,
        .probedMantleMeltFraction = 0.0,
        .probedThermalLithosphereThicknessMeters = 48200.0,
        .probedMantleDynamicViscosityPascalSeconds = 2.5e21,
        .probedMantleHorizontalSpeedMetersPerSecond = 6.0e-10,
        .probedMantleUpwellingVelocityMetersPerSecond = 8.0e-10,
    };
    hud.togglePlanetSurfaceInspector();
    hud.publishPlanetSurfaceOverlay(true, false, false, false, false, false, 0.0,
        PlanetSessionStage::GenerationInspector, PlanetLaunchMode::GenerationInspector);
    hud.publishPlanetGridControls(true, simulation::sphere::standardPlanetarySubdivisionLevel, 2562U, 7680U,
        true, true, false);
    hud.publishPlanetGenerationDiagnostics(reading);
    context->Update();

    const bool gridPanelVisible = element("planet-grid-panel")->IsVisible(true) &&
        element("planet-grid-summary")->GetInnerRML() == "2562 cells · 7680 edges";
    // Clicking non-button text inside #planet-grid-panel must NOT fall through onto the globe.
    navigation.sessionStage = PlanetSessionStage::GenerationInspector;
    navigation.pickedSurfaceDirection.reset();
    const auto gridSummaryPoint = elementCenter(*element("planet-grid-summary")) / pixelDensity;
    SDL_Event gridSummaryDown{};
    gridSummaryDown.button = {.type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT, .x = gridSummaryPoint.x, .y = gridSummaryPoint.y};
    SDL_Event gridSummaryUp{};
    gridSummaryUp.button = {.type = SDL_EVENT_MOUSE_BUTTON_UP, .button = SDL_BUTTON_LEFT, .x = gridSummaryPoint.x, .y = gridSummaryPoint.y};
    static_cast<void>(handleSurfaceNavigation(gridSummaryDown, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(gridSummaryUp, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool gridPanelSwallowedClick = !navigation.pickedSurfaceDirection.has_value();

    // Projected 2,562-cell map keeps authoritative cooling-region temperature invariant and lid-load details visible.
    const auto baseCooling = simulation::postImpact::evaluatePostImpactPlanetCooling(0.0);
    if (!baseCooling) return false;
    auto loadedCooling = *baseCooling;
    const auto& coarseGrid = simulation::postImpact::postImpactPlanetGrid();
    loadedCooling.lidBoundaryLoads[0] = {2.0, 0.0, 6.0e6, 12.0e6, 210.0};
    const auto loadedRelief = engine::surfaceExplorer::buildRegionalSurfaceRelief(loadedCooling, radiusMeters);
    const auto fineGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, radiusMeters);
    auto projectedFineMap = render::world::buildProjectedPlanetSurfaceMap(fineGrid, loadedCooling, loadedRelief, 1U);
    auto secularSample = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}, fineGrid);
    render::world::attachSecularThermalLayers(
        secularSample, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, projectedFineMap);
    // Verify smooth barycentric refinement (2,562 -> 10,242) preserves geothermal range cleanly.
    const auto highDetailGrid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::highDetailPlanetarySubdivisionLevel, radiusMeters);
    auto highDetailSecularMap = render::world::buildProjectedPlanetSurfaceMap(highDetailGrid, loadedCooling, loadedRelief, 2U);
    render::world::attachSecularThermalLayers(
        secularSample, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux, highDetailSecularMap);
    const bool refinementPreservedRange =
        highDetailSecularMap.geothermalHeatFlux.values.size() == highDetailGrid->totalCellCount &&
        highDetailSecularMap.geothermalHeatFlux.minimum >= projectedFineMap.geothermalHeatFlux.minimum - 1.0 &&
        highDetailSecularMap.geothermalHeatFlux.maximum <= projectedFineMap.geothermalHeatFlux.maximum + 1.0;
    const std::size_t loadedCoarseRegion = coarseGrid.edges[0].firstCellIndex;
    const auto& loadedDirection = coarseGrid.cellDirections[loadedCoarseRegion];
    const glm::dvec3 probeVector{loadedDirection.coordinateX, loadedDirection.coordinateY, loadedDirection.coordinateZ};
    const simulation::astronomy::PlanetaryAstronomyState defaultAstronomy{};
    const auto probedCoarse = buildProbedPlanetCell(probeVector, loadedCooling, loadedRelief, {}, defaultAstronomy, radiusMeters);
    const auto probedFine = buildProbedPlanetCell(
        probeVector, loadedCooling, loadedRelief, {}, defaultAstronomy, radiusMeters,
        projectedFineMap.grid.get(), projectedFineMap.temperature.values);
    const bool authoritativeTemperatureInvariant =
        probedCoarse.regionIndex == probedFine.regionIndex &&
        probedCoarse.surfaceTemperatureKelvin == probedFine.surfaceTemperatureKelvin &&
        probedFine.gridTotalCellCount == fineGrid->totalCellCount;
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::LidLoad,
        projectedFineMap, probedFine.gridCellIndex, probedFine.regionIndex, true);
    context->Update();
    auto* lidReadings = element("surface-lid-load-readings");
    const bool lidLoadTwoColumnCompact = lidReadings && lidReadings->GetNumChildren() >= 2 &&
        std::abs(lidReadings->GetChild(0)->GetAbsoluteOffset(Rml::BoxArea::Border).y -
                 lidReadings->GetChild(1)->GetAbsoluteOffset(Rml::BoxArea::Border).y) <= 2.0f &&
        lidReadings->GetChild(1)->GetAbsoluteOffset(Rml::BoxArea::Border).x >
            lidReadings->GetChild(0)->GetAbsoluteOffset(Rml::BoxArea::Border).x;
    const bool projectedLidLoadDetailsVisible = lidReadings && lidReadings->IsVisible(true) &&
        lidLoadTwoColumnCompact &&
        element("surface-lid-load-heading")->GetInnerRML().find("Strongest border") != std::string::npos;
    const bool secularOverlayClicked = clickElement("overlay-geothermal-heat-flux");
    const auto secularOverlaySelected = hud.consumePendingOrbitalDiagnosticOverlayMode();
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux,
        projectedFineMap, probedFine.gridCellIndex, probedFine.regionIndex, true);
    context->Update();
    const bool locationOnlyShowsProbeOnGlobe =
        element("surface-cell-probe")->IsVisible(true) &&
        !element("surface-explorer-readings")->IsVisible(true) &&
        element("surface-map-scale-title")->GetInnerRML() == "Geothermal heat flux" &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Thermal gradient [V]" &&
        element("probe-cell-mantle-temperature")->GetInnerRML() == "1584.2 K" &&
        element("probe-cell-mantle-flow")->GetInnerRML().find("cm/yr") != std::string::npos &&
        element("probe-cell-mantle-viscosity")->GetInnerRML().find("Pa·s") != std::string::npos;
    const bool convectionOverlayClicked = clickElement("overlay-mantle-convection");
    const auto convectionOverlaySelected = hud.consumePendingOrbitalDiagnosticOverlayMode();
    render::world::refreshPlanetSurfaceMapGradientOverlays(
        engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection, projectedFineMap);
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection,
        projectedFineMap, probedFine.gridCellIndex, probedFine.regionIndex, true);
    context->Update();
    auto* rampElement = element("surface-map-ramp");
    const auto nanSequentialColor = render::world::surfaceMapColor(std::numeric_limits<double>::quiet_NaN());
    const auto nanDivergingColor = render::world::divergingConvectionColor(std::numeric_limits<double>::quiet_NaN());
    const bool paletteNanSafe =
        std::isfinite(nanSequentialColor.r) && std::isfinite(nanSequentialColor.g) && std::isfinite(nanSequentialColor.b) &&
        std::isfinite(nanDivergingColor.r) && std::isfinite(nanDivergingColor.g) && std::isfinite(nanDivergingColor.b);
    const bool vikPaletteEndpointsMatch = paletteNanSafe && rampElement && rampElement->GetNumChildren() == 9 &&
        rampElement->GetChild(0)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(2, 10, 39, 255) &&
        rampElement->GetChild(4)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(246, 245, 244, 255) &&
        rampElement->GetChild(8)->GetProperty<Rml::Colourb>("background-color") == Rml::Colourb(39, 4, 8, 255);
    bool flowVectorsAlignedWithVelocity = false;
    bool zeroDivergenceBoundaryHighlighted = false;
    for (std::size_t cellIndex = 0U; cellIndex < projectedFineMap.tangentVectorsAndStrengths.size(); ++cellIndex) {
        const glm::vec4 arrow = projectedFineMap.tangentVectorsAndStrengths[cellIndex];
        const glm::vec3 velocity = projectedFineMap.mantleHorizontalVelocitiesMetersPerSecond[cellIndex];
        const float speed = glm::length(velocity);
        if (arrow.w > 0.1f && speed > 1.0e-18f) {
            const auto& direction = fineGrid->cellDirections[cellIndex];
            const float normalDot = std::abs(
                arrow.x * static_cast<float>(direction.coordinateX) +
                arrow.y * static_cast<float>(direction.coordinateY) +
                arrow.z * static_cast<float>(direction.coordinateZ));
            const float alignmentDot = glm::dot(glm::vec3{arrow.x, arrow.y, arrow.z}, velocity / speed);
            if (normalDot < 1.0e-3f && alignmentDot > 0.999f) {
                flowVectorsAlignedWithVelocity = true;
                break;
            }
        }
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < fineGrid->edges.size(); ++edgeIndex) {
        const auto& edge = fineGrid->edges[edgeIndex];
        const double firstValue = projectedFineMap.mantleConvection.values[edge.firstCellIndex];
        const double secondValue = projectedFineMap.mantleConvection.values[edge.secondCellIndex];
        if (((firstValue > 0.0 && secondValue <= 0.0) || (firstValue <= 0.0 && secondValue > 0.0)) &&
            projectedFineMap.edgeOverlayColorsAndWeights[edgeIndex].w > 0.5f) {
            zeroDivergenceBoundaryHighlighted = true;
            break;
        }
    }
    const bool exactHereLabel = !projectedFineMap.secularLayersInterpolated &&
        element("surface-map-here")->GetInnerRML().find("Here ") == 0U;
    hud.publishPlanetMap(true, engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection,
        highDetailSecularMap, 0U, probedFine.regionIndex, true);
    context->Update();
    const bool interpolatedHereLabel = highDetailSecularMap.secularLayersInterpolated &&
        element("surface-map-here")->GetInnerRML().find("Interpolated ") == 0U;
    const bool convectionOverlayValid = convectionOverlayClicked &&
        convectionOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::MantleConvection &&
        element("surface-map-scale-title")->GetInnerRML() == "Mantle upwelling / downwelling" &&
        exactHereLabel && interpolatedHereLabel &&
        element("planet-grid-toggle-vectors")->GetInnerRML() == "Mantle flow [V]" &&
        vikPaletteEndpointsMatch && flowVectorsAlignedWithVelocity && zeroDivergenceBoundaryHighlighted &&
        projectedFineMap.mantleConvection.minimum < 0.0 &&
        projectedFineMap.mantleConvection.maximum > 0.0 &&
        projectedFineMap.mantleConvection.minimum == -projectedFineMap.mantleConvection.maximum &&
        !projectedFineMap.mantleHorizontalVelocitiesMetersPerSecond.empty();
    const bool simulationTabClicked = clickElement("surface-inspect-simulation");
    context->Update();
    const bool secularLayerLegendValid = secularOverlayClicked && refinementPreservedRange &&
        locationOnlyShowsProbeOnGlobe && convectionOverlayValid && simulationTabClicked &&
        secularOverlaySelected == engine::camera::OrbitalDiagnosticOverlayMode::GeothermalHeatFlux &&
        element("surface-secular-thermal")->IsVisible(true) &&
        element("surface-conservation-ledger")->IsVisible(true) &&
        element("secular-mantle-temperature")->GetInnerRML() == "1580.1 K" &&
        element("secular-lower-mantle-contrast")->GetInnerRML() == "1625.0 K · Δ221.4 K" &&
        element("secular-mantle-convection")->GetInnerRML().find("· 14") != std::string::npos;
    // Switch back to Location tab so subsequent 3D transition checks see explorer readings cleanly.
    const bool backToLocationTab = clickElement("surface-inspect-location");
    context->Update();

    const bool coarseButtonRemoved = element("planet-grid-level-coarse") == nullptr;
    const bool gridHeadingSeparated = boxesSeparatedVertically(
        *element("planet-grid-panel")->GetChild(0), *element("planet-grid-summary"));

    const bool clickedHighDetailGrid = clickElement("planet-grid-level-high-detail");
    const auto gridControlAction = hud.takePlanetGridControlAction();
    const bool highDetailRequested = clickedHighDetailGrid && gridControlAction &&
        gridControlAction->targetSubdivisionLevel == simulation::sphere::highDetailPlanetarySubdivisionLevel;

    navigation.sessionStage = PlanetSessionStage::GenerationInspector;
    navigation.pickedSurfaceDirection.reset();
    SDL_Event vectorKey{};
    vectorKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_V};
    SDL_Event edgeKey{};
    edgeKey.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_B};
    const bool previousVectors = navigation.showVectorOverlay;
    const bool previousEdges = navigation.showEdgeOverlay;
    static_cast<void>(handleSurfaceNavigation(vectorKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    static_cast<void>(handleSurfaceNavigation(edgeKey, nullptr, viewport, hud, navigation, controls, explorer, radiusMeters));
    const bool overlayHotkeysToggled =
        navigation.showVectorOverlay != previousVectors && navigation.showEdgeOverlay != previousEdges;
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
    const bool inspectorValid = gridPanelVisible && gridPanelSwallowedClick &&
        coarseButtonRemoved && gridHeadingSeparated && backToLocationTab &&
        authoritativeTemperatureInvariant && projectedLidLoadDetailsVisible && secularLayerLegendValid &&
        highDetailRequested && overlayHotkeysToggled &&
        pickedInInspector && tabClearedStalePick &&
        !element("planet-generation-banner")->IsVisible(true) &&
        !element("surface-cell-probe")->IsVisible(true) &&
        element("surface-explorer-readings")->IsVisible(true) &&
        element("probe-enter-surface") == nullptr &&
        element("jump-hundred-years")->IsVisible(true) &&
        element("jump-ten-thousand-years")->IsVisible(true) &&
        element("jump-million-years")->IsVisible(true) &&
        element("jump-five-hundred-million-years")->IsVisible(true) &&
        !element("jump-one-hour")->IsVisible(true) &&
        element("probe-cell-grid-index")->GetInnerRML() == "1234 / 2562 (6-gon)" &&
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
