// Cohesive map POI, atlas labels, contours, layers panel, Tab In-Game Map, and Incoming Bolide UI test (479 lines).
#include "planet-poi/fn/ProjectPointsOfInterest.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include "planet/service/PlanetControl.hpp"
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>

namespace derivean::application::test {
namespace {

bool captureProofFrame(render::device::GraphicsDevice& graphics, ui::DiagnosticHud& desktop, DesktopScene& scene,
                       const char* fileName) {
    PresentedFrame frame;
    if (drawDesktop(graphics, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
        return false;
    }
    const char* outputDirectory = std::getenv("DERIVEAN_CAPTURE_MAP_POI_DIR");
    if (outputDirectory == nullptr || *outputDirectory == '\0') {
        return true;
    }
    const auto surface = frame.download();
    if (!surface) {
        return false;
    }
    std::filesystem::create_directories(outputDirectory);
    const auto outputPath = std::filesystem::path(outputDirectory) / fileName;
    if (!SDL_SavePNG(surface.get(), outputPath.string().c_str())) {
        std::fprintf(stderr, "[map-poi-ui-test] Failed to save %s: %s\n", outputPath.string().c_str(), SDL_GetError());
        return false;
    }
    std::printf("[map-poi-ui-test] Captured %s\n", outputPath.string().c_str());
    return true;
}

bool clickElementByIdentifier(ui::DiagnosticHud& desktop, const std::string& identifier) {
    auto* found = desktop.document()->GetElementById(identifier);
    if (!found || !found->IsVisible(true)) {
        return false;
    }
    const auto bounds = readElementBoundsLogical(desktop, identifier);
    const float centerX = bounds.left + bounds.width * 0.5f;
    const float centerY = bounds.top + bounds.height * 0.5f;
    sendMouseMotion(desktop, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, centerX, centerY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, centerX, centerY);
    return true;
}

bool runMapPointOfInterestVerification(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);

    auto fail = [&](const char* message) {
        std::fprintf(stderr, "[map-poi-ui-test] %s\n", message);
        scene.releaseRenderResources();
        return false;
    };

    engine::planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 4U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 150U;
    configuration.mixingAmplitude = 0.05;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to initialize and evolve Seed 42 planet.");
    }

    // 1. P toggles Globe -> 2:1 Flat Map in Orbital view with ZERO bottom hint blurb and clean default map
    //    (POI pins, bolide markers, and cartographic atlas labels OFF by default; Natural layer & contours active by
    //    default).
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    if (!scene.planet.view().flatMap || !drawTestFrame(graphics, desktop, scene)) {
        return fail("P failed to switch Orbital Globe to 2:1 Flat Map.");
    }
    if (scene.planet.view().layer != engine::planetView::Layer::natural) {
        return fail("Expected default map layer to be Natural.");
    }
    auto* contoursButton = desktop.document()->GetElementById("toggleContours");
    if (!scene.planet.view().showContours || !contoursButton || !contoursButton->IsVisible(true) ||
        !contoursButton->IsClassSet("chosen")) {
        return fail("Expected topographic contours and #toggleContours button to start active by default.");
    }
    sendKeyDown(desktop, SDLK_C, SDL_KMOD_NONE, SDL_SCANCODE_C);
    if (scene.planet.view().showContours || contoursButton->IsClassSet("chosen")) {
        return fail("C failed to toggle topographic contours OFF and clear .chosen on #toggleContours.");
    }
    if (!clickElementByIdentifier(desktop, "toggleContours") || !scene.planet.view().showContours ||
        !contoursButton->IsClassSet("chosen")) {
        return fail("Clicking #toggleContours failed to restore topographic contours ON and sync .chosen.");
    }
    auto* terrainStatus = desktop.document()->GetElementById("localTerrainStatus");
    if (terrainStatus != nullptr && (terrainStatus->IsVisible(true) || !terrainStatus->GetInnerRML().empty())) {
        return fail("Bottom map hint blurb must be completely removed on 2:1 map.");
    }
    if (desktop.visiblePointOfInterestClusterCount() != 0U || desktop.atlasLabelsVisible() ||
        desktop.bolideMarkersVisible()) {
        return fail("Expected POI pins, bolide markers, and atlas labels to start OFF by default on 2:1 map.");
    }

    // 2. L opens Map Legend showing all 5 categories (including 0-count rows) and working All/None/category filters.
    sendKeyDown(desktop, SDLK_L, SDL_KMOD_NONE, SDL_SCANCODE_L);
    if (!desktop.legendPanelVisible() || !desktop.document()->GetElementById("legendPanel")->IsVisible(true)) {
        return fail("L failed to open #legendPanel.");
    }
    for (const char* filterIdentifier : {"poiFilter_volcano", "poiFilter_fault", "poiFilter_peak", "poiFilter_basin",
                                         "poiFilter_anomaly", "poiFilter_bolides"}) {
        if (!desktop.document()->GetElementById(filterIdentifier)) {
            return fail("Missing POI category filter row in #legendPanel (0-count rows must remain visible).");
        }
    }
    if (desktop.document()->GetElementById("legendListHeader") != nullptr ||
        desktop.document()->GetElementById("legendPoiList") != nullptr) {
        return fail("#legendPanel must not contain the removed Landmarks list.");
    }
    const auto legendPanelBounds = readElementBoundsLogical(desktop, "legendPanel");
    const auto legendFiltersBounds = readElementBoundsLogical(desktop, "legendCategoryFilters");
    const float legendTrailingBottomGap =
        (legendPanelBounds.top + legendPanelBounds.height) - (legendFiltersBounds.top + legendFiltersBounds.height);
    if (legendTrailingBottomGap < 6.0f || legendTrailingBottomGap > 16.0f) {
        return fail("#legendPanel trailing bottom padding is not compact around #legendCategoryFilters.");
    }
    if (!clickElementByIdentifier(desktop, "poiFilterAll") || desktop.visiblePointOfInterestClusterCount() == 0U ||
        !desktop.bolideMarkersVisible()) {
        return fail("All quick filter did not enable POI pins and bolide markers in 1 click.");
    }
    if (!clickElementByIdentifier(desktop, "poiFilter_bolides") || desktop.bolideMarkersVisible() ||
        !clickElementByIdentifier(desktop, "poiFilter_bolides") || !desktop.bolideMarkersVisible()) {
        return fail("poiFilter_bolides failed to toggle bolide marker visibility.");
    }
    if (!clickElementByIdentifier(desktop, "poiFilterNone") || desktop.visiblePointOfInterestClusterCount() != 0U ||
        desktop.bolideMarkersVisible()) {
        return fail("None quick filter did not hide all POI pins and bolide markers in 1 click.");
    }
    if (!clickElementByIdentifier(desktop, "poiFilterAll") || desktop.visiblePointOfInterestClusterCount() == 0U ||
        !desktop.bolideMarkersVisible()) {
        return fail("All quick filter did not restore POI pins and bolide markers in 1 click.");
    }

    // 3. N toggles cartographic atlas labels ON and back OFF cleanly (without opening New Planet setup).
    sendKeyDown(desktop, SDLK_N, SDL_KMOD_NONE, SDL_SCANCODE_N);
    if (desktop.setupVisible() || !desktop.atlasLabelsVisible() || desktop.visibleAtlasLabelCount() == 0U ||
        !desktop.document()->GetElementById("atlasLabelLayer")->IsVisible(true)) {
        return fail("N failed to show cartographic atlas labels without opening setup.");
    }
    sendKeyDown(desktop, SDLK_N, SDL_KMOD_NONE, SDL_SCANCODE_N);
    if (desktop.atlasLabelsVisible() || desktop.document()->GetElementById("atlasLabelLayer")->IsVisible(true)) {
        return fail("Second N failed to hide cartographic atlas labels.");
    }
    sendKeyDown(desktop, SDLK_N, SDL_KMOD_NONE, SDL_SCANCODE_N);
    if (!desktop.atlasLabelsVisible() || !desktop.document()->GetElementById("atlasLabelLayer")->IsVisible(true)) {
        return fail("Third N failed to restore cartographic atlas labels.");
    }

    // Center flat map on the active volcanic/tectonic hemisphere so Volcanoes, Faults, Peaks & Basins cluster cleanly.
    auto overviewView = scene.planet.view();
    overviewView.flatCenterLongitudeRadians = -135.0 * (3.14159265358979323846 / 180.0);
    overviewView.flatCenterLatitudeRadians = 0.0;
    if (!scene.planet.applyView(overviewView) || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to frame active hemisphere on 2:1 flat map.");
    }

    // 4. Click a multi-column clustered pin (count >= 2 at distinct columns) -> #poiPopover and capture Proof PNG #1.
    std::string chosenPinIdentifier = "poiPin_0";
    double chosenPinLongitudeDegrees = -135.0;
    double chosenPinLatitudeDegrees = 0.0;
    std::size_t chosenClusterSize = 0U;
    std::size_t chosenDistinctColumns = 0U;
    const auto* preparedFrame = scene.planet.presented();
    if (preparedFrame && preparedFrame->pointOfInterestCatalog) {
        const auto viewport = desktop.planetViewport();
        const auto projected = engine::planetPointOfInterest::projectPointsOfInterest(
            *preparedFrame->pointOfInterestCatalog, {}, preparedFrame->view, static_cast<double>(viewport.w),
            static_cast<double>(viewport.h));
        const auto clusters = engine::planetPointOfInterest::clusterProjectedPointsOfInterest(
            projected, *preparedFrame->pointOfInterestCatalog,
            engine::planetPointOfInterest::defaultPointOfInterestClusterRadiusPixels);
        std::size_t bestIndex = 0U;
        for (std::size_t index = 0U; index < clusters.size(); ++index) {
            if (clusters[index].screenHorizontalPixels <= 300.0 ||
                clusters[index].screenHorizontalPixels >= static_cast<double>(viewport.w) - 40.0 ||
                clusters[index].screenVerticalPixels <= 48.0 ||
                clusters[index].screenVerticalPixels >= static_cast<double>(viewport.h) - 64.0) {
                continue;
            }
            std::vector<std::uint32_t> uniqueColumns;
            for (const std::size_t catalogIndex : clusters[index].memberIndices) {
                const std::uint32_t column =
                    preparedFrame->pointOfInterestCatalog->pointsOfInterest[catalogIndex].columnIndex;
                if (std::ranges::find(uniqueColumns, column) == uniqueColumns.end()) {
                    uniqueColumns.push_back(column);
                }
            }
            if (uniqueColumns.size() > chosenDistinctColumns ||
                (uniqueColumns.size() == chosenDistinctColumns &&
                 clusters[index].memberIndices.size() > chosenClusterSize)) {
                chosenDistinctColumns = uniqueColumns.size();
                chosenClusterSize = clusters[index].memberIndices.size();
                bestIndex = index;
            }
        }
        chosenPinIdentifier = "poiPin_" + std::to_string(bestIndex);
        if (bestIndex < clusters.size() && !clusters[bestIndex].memberIndices.empty()) {
            double sumLongitude = 0.0;
            double sumLatitude = 0.0;
            for (const std::size_t catalogIndex : clusters[bestIndex].memberIndices) {
                const auto& member = preparedFrame->pointOfInterestCatalog->pointsOfInterest[catalogIndex];
                sumLongitude += member.longitudeDegrees;
                sumLatitude += member.latitudeDegrees;
            }
            const double count = static_cast<double>(clusters[bestIndex].memberIndices.size());
            chosenPinLongitudeDegrees = sumLongitude / count;
            chosenPinLatitudeDegrees = sumLatitude / count;
        }
    }
    std::printf("[map-poi-ui-test] Clicked %s (members=%zu distinctColumns=%zu at lat=%.1f lon=%.1f)\n",
                chosenPinIdentifier.c_str(), chosenClusterSize, chosenDistinctColumns, chosenPinLatitudeDegrees,
                chosenPinLongitudeDegrees);
    if (!clickElementByIdentifier(desktop, chosenPinIdentifier) || !desktop.pointOfInterestPopoverVisible() ||
        !desktop.document()->GetElementById("poiPopover")->IsVisible(true)) {
        return fail("Single-click on POI pin did not open #poiPopover.");
    }
    const std::string lockedPopoverMarkup = desktop.document()->GetElementById("poiPopoverList")->GetInnerRML();
    if (lockedPopoverMarkup.find("Locked") == std::string::npos ||
        lockedPopoverMarkup.find("4.568 Gyr") == std::string::npos ||
        scene.planet.enterLocalSurface(core::Vector3Double{0.96, -0.24, 0.14}).has_value() ||
        scene.planet.watchNextUpcomingBolide().has_value()) {
        return fail("Expected locked POI Land button and refused 3D entry/bolide watch during incomplete Deep Time.");
    }
    if (!captureProofFrame(graphics, desktop, scene, "01_flat_map_poi_clusters_and_legend.png")) {
        return fail("Failed to capture Proof PNG #1.");
    }

    // 5. Esc closes #poiPopover first, then #legendPanel, without opening Home Menu.
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.pointOfInterestPopoverVisible() || !desktop.legendPanelVisible() || desktop.homeMenuVisible()) {
        return fail("First Esc should close #poiPopover while keeping #legendPanel open.");
    }
    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
    if (desktop.legendPanelVisible() || desktop.homeMenuVisible()) {
        return fail("Second Esc should close #legendPanel before opening Home Menu.");
    }

    // 6. Zoom into the clustered region to spread pins into individuals, open #mapLayersPanel, pick Temperature -> #2.
    auto zoomedView = scene.planet.view();
    zoomedView.flatZoom = 3.5;
    zoomedView.flatCenterLongitudeRadians = chosenPinLongitudeDegrees * (3.14159265358979323846 / 180.0);
    zoomedView.flatCenterLatitudeRadians = chosenPinLatitudeDegrees * (3.14159265358979323846 / 180.0);
    if (!scene.planet.applyView(zoomedView) || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to apply zoomed flat map framing.");
    }
    if (chosenDistinctColumns >= 2U && desktop.visiblePointOfInterestClusterCount() < 2U) {
        return fail("Expected zooming into a multi-column cluster to spread pins into >= 2 visible items.");
    }
    sendKeyDown(desktop, SDLK_M, SDL_KMOD_NONE, SDL_SCANCODE_M);
    if (!desktop.mapLayersPanelVisible() || !desktop.document()->GetElementById("mapLayersPanel")->IsVisible(true) ||
        desktop.document()->GetElementById("mapVector_none") != nullptr) {
        return fail("M failed to open streamlined #mapLayersPanel without Vector Arrows section.");
    }
    const auto layersPanelBounds = readElementBoundsLogical(desktop, "mapLayersPanel");
    const auto shortcutStripBounds = readElementBoundsLogical(desktop, "shortcutStrip");
    if (layersPanelBounds.top + layersPanelBounds.height >= shortcutStripBounds.top - 4.0f) {
        return fail("#mapLayersPanel collided vertically with bottom-left #shortcutStrip.");
    }
    if (!clickElementByIdentifier(desktop, "mapLayer_temperature") ||
        scene.planet.view().layer != engine::planetView::Layer::temperature) {
        return fail("Single-click Temperature in #mapLayersPanel failed.");
    }
    if (!captureProofFrame(graphics, desktop, scene, "02_flat_map_zoomed_spread_and_layers.png")) {
        return fail("Failed to capture Proof PNG #2.");
    }
    sendKeyDown(desktop, SDLK_M, SDL_KMOD_NONE, SDL_SCANCODE_M);
    if (desktop.mapLayersPanelVisible()) {
        return fail("Second M did not close #mapLayersPanel.");
    }

    // 7. Switch to Sandbox (#597) where 3D landing is unlocked immediately, land on the sunlit hemisphere in 3D,
    //    press Tab for In-Game Map, press P inside Tab Map -> 3D Globe Proof #3, then double-click globe to teleport
    //    straight back to 3D surface!
    if (!scene.planet.start(makeFastSandboxTestConfiguration(4U, 597U, 4568U)) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to initialize Sandbox planet for unlocked 3D surface, Tab Map, and Bolide Watch checks.");
    }
    sendKeyDown(desktop, SDLK_L, SDL_KMOD_NONE, SDL_SCANCODE_L);
    if (!clickElementByIdentifier(desktop, "poiFilterAll")) {
        return fail("Failed enabling POI and bolide markers on Sandbox planet.");
    }
    sendKeyDown(desktop, SDLK_L, SDL_KMOD_NONE, SDL_SCANCODE_L);
    const core::Vector3Double sunlitLandingDirection{0.96, -0.24, 0.14};
    if (!scene.planet.setLayer(engine::planetView::Layer::natural) || !scene.planet.setFlatMap(true) ||
        !scene.planet.enterLocalSurface(sunlitLandingDirection) || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to enter 3D surface mode on Sandbox planet.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || !scene.planet.view().flatMap ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Tab from 3D surface did not open In-Game Map overlay.");
    }
    if (terrainStatus != nullptr && (terrainStatus->IsVisible(true) || !terrainStatus->GetInnerRML().empty())) {
        return fail("Bottom map hint blurb unexpectedly appeared inside Tab In-Game Map.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    if (!scene.planet.surfaceMapOverlayOpen() || scene.planet.view().flatMap ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("P inside Tab In-Game Map failed to switch to 3D Globe projection.");
    }
    if (desktop.visiblePointOfInterestClusterCount() == 0U) {
        return fail("Expected visible front-hemisphere POI pins on 3D Globe inside Tab Map.");
    }
    if (!captureProofFrame(graphics, desktop, scene, "03_tab_map_globe_projection_poi.png")) {
        return fail("Failed to capture Proof PNG #3.");
    }

    // Double-click center of 3D Globe inside Tab Map -> teleports straight to 3D surface!
    const auto globeViewport = desktop.planetViewport();
    const float globeCenterX = static_cast<float>(globeViewport.x) + static_cast<float>(globeViewport.w) * 0.5f;
    const float globeCenterY = static_cast<float>(globeViewport.y) + static_cast<float>(globeViewport.h) * 0.5f;
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, globeCenterX, globeCenterY, 2U,
                    5'000'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, globeCenterX, globeCenterY, 2U,
                    5'020'000'000U);
    if (!scene.planet.surfaceActive() || scene.planet.surfaceMapOverlayOpen()) {
        return fail("Double-click on 3D Globe inside Tab In-Game Map failed to teleport back to 3D.");
    }

    // 8. F1 Help documents P, C, L, M, A, N, and Tab cleanly.
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1);
    const std::string helpMarkup = desktop.document()->GetElementById("guide")->GetInnerRML();
    if (!desktop.helpVisible() || helpMarkup.find("POI legend") == std::string::npos ||
        helpMarkup.find("Map layers selector") == std::string::npos ||
        helpMarkup.find("Terrain archetypes") == std::string::npos ||
        helpMarkup.find("Toggle landmark names on map") == std::string::npos ||
        helpMarkup.find("Toggle contour lines") == std::string::npos || helpMarkup.find("Globe") == std::string::npos) {
        return fail("F1 Help guide missing updated P/C/L/M/A/N/Tab documentation.");
    }
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1);

    // 9. Tab from 3D after teleporting from 3D Globe remembers Globe across Tab <-> Tab cycles; pressing P switches
    //    back to 2:1 Flat Map for Incoming Bolide tracker verification + popover + 1-click "Watch Impact (T-25s)" ->
    //    Day-Time 3D lookout, live HUD countdown pill, 3D bolide voxel cluster, and permanent crater excavation!
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || scene.planet.view().flatMap) {
        return fail("Tab from 3D after 3D Globe teleport failed to remember Globe projection.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (scene.planet.surfaceMapOverlayOpen() || !scene.planet.surfaceActive()) {
        return fail("Tab from remembered Globe map failed to return to 3D.");
    }
    sendKeyDown(desktop, SDLK_TAB, SDL_KMOD_NONE, SDL_SCANCODE_TAB);
    if (!scene.planet.surfaceMapOverlayOpen() || scene.planet.view().flatMap) {
        return fail("Tab cycle failed to keep remembered Globe projection.");
    }
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    sendKeyDown(desktop, SDLK_R, SDL_KMOD_NONE, SDL_SCANCODE_R);
    if (!scene.planet.surfaceMapOverlayOpen() || !scene.planet.view().flatMap ||
        !drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to switch to 2:1 Flat Map for Incoming Bolide verification.");
    }
    if (!desktop.incomingBolideMarkerVisible() || !desktop.document()->GetElementById("incomingBolidePin") ||
        !desktop.document()->GetElementById("incomingBolidePin")->IsVisible(true)) {
        return fail("Expected visible Incoming Bolide pin and label on 2:1 Flat Map.");
    }
    const auto preparedBolideFrame = scene.planet.prepare();
    if (!preparedBolideFrame || !(*preparedBolideFrame)->upcomingBolide.has_value()) {
        return fail("Missing deterministic upcoming bolide forecast on PlanetFrame.");
    }
    const auto watchedBolide = *(*preparedBolideFrame)->upcomingBolide;

    // Also verify Incoming Bolide pin renders cleanly on the front hemisphere of the Orbital Globe!
    sendKeyDown(desktop, SDLK_P, SDL_KMOD_NONE, SDL_SCANCODE_P);
    constexpr double radiansPerDegree = 3.14159265358979323846 / 180.0;
    auto globeFacingBolideView = scene.planet.view();
    globeFacingBolideView = engine::planetView::setViewSphericalAngles(
        globeFacingBolideView, -watchedBolide.longitudeDegrees * radiansPerDegree,
        watchedBolide.latitudeDegrees * radiansPerDegree);
    if (!scene.planet.applyView(globeFacingBolideView) || !drawTestFrame(graphics, desktop, scene) ||
        !desktop.incomingBolideMarkerVisible()) {
        return fail("Expected visible Incoming Bolide pin on front hemisphere of Orbital Globe.");
    }

    // Click Incoming Bolide pin -> opens #bolidePopover -> click "Watch Impact (T-25s)"!
    if (!clickElementByIdentifier(desktop, "incomingBolidePin") || !desktop.bolidePopoverVisible() ||
        !desktop.document()->GetElementById("watchBolideImpact") ||
        !desktop.document()->GetElementById("watchBolideImpact")->IsVisible(true)) {
        return fail("Clicking #incomingBolidePin did not open #bolidePopover with Watch Impact button.");
    }
    const std::string bolidePopoverMarkup = desktop.document()->GetElementById("bolidePopoverBody")->GetInnerRML();
    if (watchedBolide.airburstOccurred && (bolidePopoverMarkup.find("Airburst") == std::string::npos ||
                                           bolidePopoverMarkup.find("No crater") == std::string::npos)) {
        return fail("Airbursting bolide popover did not display Airburst / No crater readout.");
    }
    if (!clickElementByIdentifier(desktop, "watchBolideImpact")) {
        return fail("Clicking #watchBolideImpact failed to start async transition to 3D lookout.");
    }
    const auto watchDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
    while (scene.planet.hasPendingSurfaceTimeTransition() && std::chrono::steady_clock::now() < watchDeadline) {
        static_cast<void>(scene.planet.pollBackgroundState());
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    static_cast<void>(scene.planet.pollBackgroundState());
    if (scene.planet.hasPendingSurfaceTimeTransition() || !drawTestFrame(graphics, desktop, scene)) {
        return fail("Clicking #watchBolideImpact failed to complete async transition to 3D lookout.");
    }
    const auto watchedStatus = scene.planet.read();
    const auto& watchedSurface = scene.planet.surfaceState();
    auto* countdownPill = desktop.document()->GetElementById("bolideCountdownPill");
    if (!watchedStatus.snapshot || watchedStatus.snapshot->sample->time.mode != simulation::time::TimeMode::DayTime ||
        !watchedSurface.active || watchedSurface.mapOverlayOpen || watchedSurface.explorer.flying ||
        !watchedSurface.activeInboundBolide.has_value() || !watchedSurface.dynamicVoxels ||
        watchedSurface.dynamicVoxels->empty() || countdownPill == nullptr || !countdownPill->IsVisible(true) ||
        countdownPill->GetInnerRML().find("Bolide T-") == std::string::npos) {
        return fail("Watch Impact (T-25s) did not land grounded in Day Time with HUD countdown pill and 3D bolide.");
    }

    // Step live surface time past T = 0 and confirm permanent crater excavation + ballistic ejecta voxels!
    const double stepThroughSeconds = watchedSurface.activeInboundBolide->remainingSeconds + 1.5;
    const int liveStepCount = std::max(1, static_cast<int>(std::ceil(stepThroughSeconds / 0.5)));
    for (int stepIndex = 0; stepIndex < liveStepCount; ++stepIndex) {
        if (!scene.planet.stepSurfaceLiveTime(0.5)) {
            return fail("stepSurfaceLiveTime failed during live bolide approach and impact.");
        }
    }
    if (!drawTestFrame(graphics, desktop, scene)) {
        return fail("Failed to render post-impact 3D surface frame with ballistic ejecta and live crater.");
    }
    const auto& postImpactSurface = scene.planet.surfaceState();
    const std::size_t committedCraterCount = (postImpactSurface.relief && postImpactSurface.relief->liveBolideCraters)
                                                 ? postImpactSurface.relief->liveBolideCraters->craters.size()
                                                 : 0U;
    const std::size_t postImpactDynamicVoxelCount =
        postImpactSurface.dynamicVoxels ? postImpactSurface.dynamicVoxels->size() : 0U;
    const bool watchedWarningCleared =
        !postImpactSurface.activeInboundBolide.has_value() ||
        postImpactSurface.activeInboundBolide->forecast.eventIdentifier != watchedBolide.eventIdentifier;
    const bool expectsSolidCrater = !watchedBolide.airburstOccurred && watchedBolide.hitsSolidCrust &&
                                    watchedBolide.predictedCrater.rimRadiusMeters > 0.0f;
    if (expectsSolidCrater) {
        if (committedCraterCount == 0U || postImpactDynamicVoxelCount == 0U || !watchedWarningCleared) {
            return fail(
                "Post-impact state missing permanent live crater, ballistic ejecta voxels, or cleared warning.");
        }
    } else if (committedCraterCount != 0U || postImpactDynamicVoxelCount != 0U || !watchedWarningCleared) {
        return fail("Airburst/braked bolide unexpectedly fabricated a crater, left ejecta voxels, or kept warning.");
    }
    std::printf("[map-poi-ui-test] bolide-watch=PASS airburst=%d craters=%zu ejectaVoxels=%zu pillCleared=%d\n",
                watchedBolide.airburstOccurred ? 1 : 0, committedCraterCount, postImpactDynamicVoxelCount,
                watchedWarningCleared ? 1 : 0);

    scene.releaseRenderResources();
    return true;
}

} // namespace

bool verifyMapPointOfInterestAndOverlayControls(render::device::GraphicsDevice& graphicsDevice) {
    if (SDL_Window* hiddenWindow = SDL_CreateWindow("DeRivean Map POI Test", 1280, 720, SDL_WINDOW_HIDDEN)) {
        render::device::GraphicsDevice desktopGraphics;
        bool passed = false;
        if (desktopGraphics.initialize(hiddenWindow)) {
            passed = runMapPointOfInterestVerification(desktopGraphics);
            desktopGraphics.shutdown();
        }
        SDL_DestroyWindow(hiddenWindow);
        return passed;
    }
    return runMapPointOfInterestVerification(graphicsDevice);
}

} // namespace derivean::application::test
