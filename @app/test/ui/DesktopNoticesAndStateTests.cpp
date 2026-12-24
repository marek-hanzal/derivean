// Cohesive UI validation and notice lifecycle test (~275 lines): disabled button states, storage notices,
// silent empty-space clicks, horizontal #feedback banner geometry, and click/timeout dismissal.
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <string>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool verifyDryCoastalLandVsOceanHudContract(ui::DiagnosticHud& desktop, DesktopScene& scene) {
    using namespace engine::surfaceExplorer;
    const auto baseStatus = scene.planet.read();
    if (!baseStatus.snapshot || baseStatus.snapshot->columns() == nullptr ||
        baseStatus.snapshot->columns()->grid == nullptr || baseStatus.snapshot->columns()->grid->triangles.empty()) {
        std::fprintf(stderr, "[ui-test] Missing snapshot grid for surface water/ice HUD verification.\n");
        return false;
    }
    const auto& baseColumns = *baseStatus.snapshot->columns();
    const auto& grid = *baseColumns.grid;
    const std::size_t cellCount = baseColumns.columnCount();
    const auto& coastalTriangle = grid.triangles.front();
    const std::uint32_t wetFrozenCell = coastalTriangle.vertexIndices[0U];
    const std::uint32_t dryFirstCell = coastalTriangle.vertexIndices[1U];
    const std::uint32_t drySecondCell = coastalTriangle.vertexIndices[2U];
    std::uint32_t iceFreeOceanCell = 0U;
    for (std::uint32_t candidate = 0U; candidate < cellCount; ++candidate) {
        if (candidate != wetFrozenCell && candidate != dryFirstCell && candidate != drySecondCell) {
            iceFreeOceanCell = candidate;
            break;
        }
    }

    auto mutatedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    std::fill(mutatedColumns->waterMassKilograms.begin(), mutatedColumns->waterMassKilograms.end(), 0.0);
    std::fill(mutatedColumns->surfaceIceFraction.begin(), mutatedColumns->surfaceIceFraction.end(), 0.0);
    mutatedColumns->waterMassKilograms[wetFrozenCell] =
        1660.0 * grid.cellAreasSquareMeters[wetFrozenCell] *
        simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    mutatedColumns->surfaceIceFraction[wetFrozenCell] = 1.0;
    mutatedColumns->waterMassKilograms[iceFreeOceanCell] =
        450.0 * grid.cellAreasSquareMeters[iceFreeOceanCell] *
        simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    auto mutatedSample = std::make_shared<engine::planetRun::PlanetSample>(*baseStatus.snapshot->sample);
    mutatedSample->columns = mutatedColumns;
    auto mutatedSnapshot = std::make_shared<engine::planetRun::Snapshot>(*baseStatus.snapshot, mutatedSample);

    const double radiusMeters = mutatedSnapshot->reference.meanSurfaceRadiusMeters;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = baseColumns.grid;
    planetary->planetSeed = 42U;
    planetary->referenceRadiusMeters = radiusMeters;
    planetary->cellElevationsMeters.assign(cellCount, 1500.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(1500.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 265.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.16f, 0.14f, 0.12f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    planetary->cellElevationsMeters[wetFrozenCell] = -1660.0;
    planetary->cellColumns[wetFrozenCell] = makeSurfaceVoxelColumn(-1660.0);
    planetary->hydrosphere.cellWaterDepthMeters[wetFrozenCell] = 1660.0f;
    planetary->hydrosphere.cellSurfaceIceFraction[wetFrozenCell] = 1.0f;
    planetary->hydrosphere.cellSeaIceThicknessMeters[wetFrozenCell] = 2.0f;
    planetary->cellElevationsMeters[iceFreeOceanCell] = -450.0;
    planetary->cellColumns[iceFreeOceanCell] = makeSurfaceVoxelColumn(-450.0);
    planetary->hydrosphere.cellWaterDepthMeters[iceFreeOceanCell] = 450.0f;
    refreshPlanetarySurfaceReliefBounds(*planetary);

    auto relief = std::make_shared<SurfaceRelief>();
    relief->reference = makeSurfaceVoxelColumn(0.0);
    relief->planetaryCells = std::move(planetary);

    const auto toGlmDirection = [](const core::Vector3Double& vector) noexcept {
        return glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ};
    };
    const glm::dvec3 dryCoastDirection = glm::normalize(0.42 * toGlmDirection(grid.cellDirections[wetFrozenCell]) +
                                                        0.29 * toGlmDirection(grid.cellDirections[dryFirstCell]) +
                                                        0.29 * toGlmDirection(grid.cellDirections[drySecondCell]));
    const std::uint32_t nearestCellAtDryCoast =
        world::voronoiSphere::locateVoronoiCell(grid, {dryCoastDirection.x, dryCoastDirection.y, dryCoastDirection.z});
    if (nearestCellAtDryCoast != wetFrozenCell) {
        std::fprintf(stderr, "[ui-test] Expected dry coastal probe to fall inside wet Voronoi cell %u (got %u).\n",
                     wetFrozenCell, nearestCellAtDryCoast);
        return false;
    }

    auto readHudStatusAt = [&](const glm::dvec3& unitDirection, double& waterDepthOut,
                               double& seaIceFractionOut) -> std::string {
        PlanetFrame frame{};
        frame.status = baseStatus;
        frame.status.snapshot = mutatedSnapshot;
        frame.selection = engine::planetView::Reading{
            .occupied = true,
            .temperatureKelvin = 265.0,
            .ironMassFraction = 0.08,
            .liquidMassFraction = 0.0,
        };
        frame.surface.active = true;
        frame.surface.relief = relief;
        frame.surface.explorer = relocateSurfaceExplorer({}, unitDirection, radiusMeters);
        refreshSurfaceGroundReadings(frame.surface, radiusMeters);
        waterDepthOut = frame.surface.surfaceWaterDepthMeters;
        seaIceFractionOut = frame.surface.surfaceSeaIceFraction;
        desktop.updatePlanet(frame);
        auto* statusElement = desktop.document()->GetElementById("localTerrainStatus");
        return statusElement != nullptr ? statusElement->GetInnerRML() : std::string{};
    };

    double dryWaterDepth = -1.0, drySeaIceFraction = -1.0;
    const std::string dryCoastStatus = readHudStatusAt(dryCoastDirection, dryWaterDepth, drySeaIceFraction);
    double frozenWaterDepth = -1.0, frozenSeaIceFraction = -1.0;
    const std::string frozenOceanStatus =
        readHudStatusAt(toGlmDirection(grid.cellDirections[wetFrozenCell]), frozenWaterDepth, frozenSeaIceFraction);
    double liquidWaterDepth = -1.0, liquidSeaIceFraction = -1.0;
    const std::string liquidOceanStatus =
        readHudStatusAt(toGlmDirection(grid.cellDirections[iceFreeOceanCell]), liquidWaterDepth, liquidSeaIceFraction);

    const bool dryLandClean = dryWaterDepth == 0.0 && drySeaIceFraction == 0.0 &&
                              dryCoastStatus.find("water") == std::string::npos &&
                              dryCoastStatus.find("ice") == std::string::npos;
    const bool frozenOceanAccurate = frozenWaterDepth > 1600.0 && frozenSeaIceFraction > 0.99 &&
                                     frozenOceanStatus.find("1.66 km water") != std::string::npos &&
                                     frozenOceanStatus.find("100% ice") != std::string::npos;
    const bool liquidOceanAccurate = liquidWaterDepth > 440.0 && liquidSeaIceFraction == 0.0 &&
                                     liquidOceanStatus.find("450.0 m water") != std::string::npos &&
                                     liquidOceanStatus.find("ice") == std::string::npos;
    if (!dryLandClean || !frozenOceanAccurate || !liquidOceanAccurate) {
        std::fprintf(stderr,
                     "[ui-test] Surface water/ice HUD accuracy failed: dry='%s' (d=%.2f i=%.2f) frozen='%s' "
                     "(d=%.2f i=%.2f) liquid='%s' (d=%.2f i=%.2f)\n",
                     dryCoastStatus.c_str(), dryWaterDepth, drySeaIceFraction, frozenOceanStatus.c_str(),
                     frozenWaterDepth, frozenSeaIceFraction, liquidOceanStatus.c_str(), liquidWaterDepth,
                     liquidSeaIceFraction);
        return false;
    }
    return true;
}

} // namespace

bool verifyDisabledStatesAndNotices(render::device::GraphicsDevice& graphics) {
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 360, 1.0f, true, false)) {
        return false;
    }
    DesktopScene scene;
    scene.planet.showInspector(true);
    desktop.bindPlanet(scene.planet);

    engine::planetRun::Configuration configuration{};
    configuration.seed = 11U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 50U;
    configuration.targetStep = 0U;
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet) ||
        !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    // 1. Live disabled validation for #runTo and #applyDepth via real keyboard/text input events.
    auto* runToButton = desktop.document()->GetElementById("runTo");
    auto* applyDepthButton = desktop.document()->GetElementById("applyDepth");
    if (!runToButton->IsClassSet("inactive") || !applyDepthButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo and #applyDepth inactive initially.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "10");
    if (runToButton->IsClassSet("inactive")) {
        auto* destinationInput =
            static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("destination"));
        std::fprintf(
            stderr, "[ui-test] Expected #runTo active for valid target step 10 (value='%s' phase=%d step=%llu/%llu).\n",
            destinationInput->GetValue().c_str(), static_cast<int>(scene.planet.read().phase),
            static_cast<unsigned long long>(scene.planet.read().snapshot->sample->time.step),
            static_cast<unsigned long long>(scene.planet.read().configuration.stepCount));
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "99");
    if (runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo active for target step 99 (clamped to maximum on launch).\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "999999999999999999999999");
    if (runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo active for overflowing digit target step.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "abc");
    if (!runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo inactive for non-numeric destination.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "destination", "");
    if (!runToButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #runTo inactive for empty destination.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Select planet center so #depthControls and #depth become visible for live input testing.
    if (!scene.planet.pick(0.5, 0.5) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "depth", "-5");
    if (!applyDepthButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #applyDepth inactive for negative depth.\n");
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "depth", "250");
    if (applyDepthButton->IsClassSet("inactive")) {
        auto* depthInput = static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("depth"));
        std::fprintf(stderr, "[ui-test] Expected #applyDepth active for valid depth 250 (value='%s' visible=%d).\n",
                     depthInput->GetValue().c_str(), depthInput->IsVisible(true) ? 1 : 0);
        scene.releaseRenderResources();
        return false;
    }
    replaceFieldText(desktop, "depth", "");
    if (!applyDepthButton->IsClassSet("inactive")) {
        std::fprintf(stderr, "[ui-test] Expected #applyDepth inactive for empty depth.\n");
        scene.releaseRenderResources();
        return false;
    }
    desktop.document()->Focus();

    // 2. Save/Load controls stay visible and permanently inactive during first-class history migration.
    if (!desktop.document()->GetElementById("savePlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("loadPlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("menuSavePlanet")->IsClassSet("inactive") ||
        !desktop.document()->GetElementById("menuLoadPlanet")->IsClassSet("inactive") ||
        scene.planet.savePlanet().has_value() || scene.planet.loadPlanet().has_value()) {
        std::fprintf(stderr, "[ui-test] Expected Save/Load controls permanently inactive and disabled.\n");
        scene.releaseRenderResources();
        return false;
    }

    // Clicking or double-clicking empty space around the globe must silently ignore the click (no #feedback spam).
    const auto viewport = desktop.planetViewport();
    const float density = desktop.displayDensityScale();
    const float emptyX = (static_cast<float>(viewport.x) + 8.0f) / density;
    const float emptyY = (static_cast<float>(viewport.y) + static_cast<float>(viewport.h) - 8.0f) / density;
    auto* feedbackBanner = desktop.document()->GetElementById("feedback");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, emptyX, emptyY, 1U, 100'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, emptyX, emptyY, 1U, 120'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, emptyX, emptyY, 2U, 200'000'000U);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, emptyX, emptyY, 2U, 220'000'000U);
    if (feedbackBanner->IsVisible(true) || scene.planet.surfaceActive()) {
        std::fprintf(stderr, "[ui-test] Clicking or double-clicking empty space unexpectedly showed #feedback.\n");
        scene.releaseRenderResources();
        return false;
    }

    // Trigger a real #feedback error via non-advancing target step submit, verify horizontal width >= 300dp &
    // dismisses.
    auto triggerFeedbackError = [&]() {
        replaceFieldText(desktop, "destination", "0");
        sendKeyDown(desktop, SDLK_RETURN);
        desktop.document()->Focus();
    };
    triggerFeedbackError();
    if (!feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Expected #feedback banner for invalid target step submission.\n");
        scene.releaseRenderResources();
        return false;
    }
    const auto feedbackBounds = readElementBoundsLogical(desktop, "feedback");
    const auto feedbackTextBounds = readElementBoundsLogical(desktop, "feedbackText");
    if (feedbackBounds.width < 300.0f || feedbackBounds.height > feedbackBounds.width ||
        feedbackTextBounds.width < 200.0f) {
        std::fprintf(stderr,
                     "[ui-test] #feedback banner collapsed instead of rendering horizontally (banner=%.1fx%.1f "
                     "text=%.1fx%.1f).\n",
                     feedbackBounds.width, feedbackBounds.height, feedbackTextBounds.width, feedbackTextBounds.height);
        scene.releaseRenderResources();
        return false;
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, feedbackBounds.left + 8.0f,
                    feedbackBounds.top + feedbackBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, feedbackBounds.left + 8.0f,
                    feedbackBounds.top + feedbackBounds.height * 0.5f);
    if (feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Clicking #feedback banner did not dismiss it.\n");
        scene.releaseRenderResources();
        return false;
    }
    // Re-trigger #feedback, verify clicking its × button dismisses it, then verify 8 s auto-dismiss.
    triggerFeedbackError();
    const auto dismissBounds = readElementBoundsLogical(desktop, "dismissFeedback");
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT,
                    dismissBounds.left + dismissBounds.width * 0.5f, dismissBounds.top + dismissBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT,
                    dismissBounds.left + dismissBounds.width * 0.5f, dismissBounds.top + dismissBounds.height * 0.5f);
    if (feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] Clicking #dismissFeedback button did not dismiss #feedback.\n");
        scene.releaseRenderResources();
        return false;
    }
    triggerFeedbackError();
    const std::uint64_t feedbackBaseNanoseconds = SDL_GetTicksNS();
    if (!feedbackBanner->IsVisible(true) || !desktop.pollNotices(feedbackBaseNanoseconds + 9'000'000'000U) ||
        feedbackBanner->IsVisible(true)) {
        std::fprintf(stderr, "[ui-test] #feedback banner did not auto-dismiss after 8 s.\n");
        scene.releaseRenderResources();
        return false;
    }

    // 3. Submitting a valid target via Enter drops focus immediately so subsequent typing cannot mutate #destination.
    auto* destinationInput =
        static_cast<Rml::ElementFormControlInput*>(desktop.document()->GetElementById("destination"));
    replaceFieldText(desktop, "destination", "10");
    sendKeyDown(desktop, SDLK_RETURN);
    sendTextInput(desktop, "xyz");
    if (desktop.document()->GetContext()->GetFocusElement() == destinationInput ||
        destinationInput->GetValue() != "10" || scene.planet.read().targetStep != 10U) {
        std::fprintf(stderr,
                     "[ui-test] Expected Enter in #destination to drop focus and launch target 10 (value='%s' "
                     "target=%llu).\n",
                     destinationInput->GetValue().c_str(),
                     static_cast<unsigned long long>(scene.planet.read().targetStep));
        scene.releaseRenderResources();
        return false;
    }
    static_cast<void>(scene.planet.pause());
    if (!waitPlanetReady(scene.planet) || !drawTestFrame(graphics, desktop, scene)) {
        scene.releaseRenderResources();
        return false;
    }

    // 4. Launching a target above stepCount via clicking #runTo clamps #destination to stepCount and drops focus.
    replaceFieldText(desktop, "destination", "99");
    const auto runToBounds = readElementBoundsLogical(desktop, "runTo");
    const float runToCenterX = runToBounds.left + runToBounds.width * 0.5f;
    const float runToCenterY = runToBounds.top + runToBounds.height * 0.5f;
    sendMouseMotion(desktop, runToCenterX, runToCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, runToCenterX, runToCenterY);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, runToCenterX, runToCenterY);
    sendTextInput(desktop, "xyz");
    if (desktop.document()->GetContext()->GetFocusElement() == destinationInput ||
        destinationInput->GetValue() != "50" || scene.planet.read().targetStep != 50U) {
        std::fprintf(stderr,
                     "[ui-test] Expected clicking #runTo with 99 to clamp to 50 and drop focus (value='%s' "
                     "target=%llu).\n",
                     destinationInput->GetValue().c_str(),
                     static_cast<unsigned long long>(scene.planet.read().targetStep));
        scene.releaseRenderResources();
        return false;
    }
    static_cast<void>(scene.planet.pause());
    static_cast<void>(waitPlanetReady(scene.planet));

    const bool surfaceWaterHudAccurate = verifyDryCoastalLandVsOceanHudContract(desktop, scene);
    scene.releaseRenderResources();
    return surfaceWaterHudAccurate;
}

} // namespace derivean::application::test
