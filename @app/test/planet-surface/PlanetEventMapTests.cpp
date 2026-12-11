#include "GpuContractTests.hpp"

#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-event-cluster/fn/ClusterPlanetEvents.hpp"
#include "planet-event-navigation/fn/ApplyPlanetEventMapAction.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "tectonic-events/fn/ReadTectonicPlanetEvents.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <format>
#include <string>
#include <vector>

namespace derivean::application::test {

namespace {

[[nodiscard]] bool verifiesZoomAndProjection() {
    using namespace engine;
    using namespace planetEvent;
    const auto turn = [](double angle) {
        return glm::dvec3{std::cos(angle), 0.0, std::sin(angle)};
    };
    const PlanetEvent first{"first", PlanetEventKind::CrustFracture, "First", turn(0.0), {}, {}, 1.0, 1.0};
    const PlanetEvent second{"second", PlanetEventKind::CrustFracture, "Second", turn(0.060), {}, {}, 1.0, 1.0};
    const PlanetEvent overlap{
        "overlap", PlanetEventKind::TerrainMovement, "Overlap", first.surfaceDirection, {}, {}, 1.0, 1.0};
    const PlanetEvent farSide{"far", PlanetEventKind::TerrainMovement, "Far", -first.surfaceDirection, {}, {}, 1.0,
                              1.0};
    const std::array events{&first, &second, &overlap, &farSide};
    camera::CameraState camera;
    constexpr glm::vec2 viewport{1440.0f, 900.0f};
    constexpr float aspectRatio = viewport.x / viewport.y;
    centerSurfaceNavigationOn(camera, first.surfaceDirection, aspectRatio);
    const auto distant = clusterPlanetEvents(events, camera, aspectRatio, viewport, 34.0f);
    camera.orbitalDistanceUnits = 12.0f;
    const auto nearby = clusterPlanetEvents(events, camera, aspectRatio, viewport, 34.0f);
    const auto globePoint = globe::projectOrbitalMapPoint(camera, aspectRatio, second.surfaceDirection);
    const auto globePicked =
        globePoint ? surfaceExplorer::pickSurfaceDestination(camera, *globePoint, aspectRatio) : std::nullopt;

    camera.orbitalFlatMapEnabled = true;
    camera.orbitalFlatZoom = 4.0f;
    camera.orbitalFlatCenterLongitudeRadians = 3.13f;
    const auto flatPoint = globe::projectOrbitalMapPoint(camera, aspectRatio, farSide.surfaceDirection);
    const auto flatPicked =
        flatPoint ? surfaceExplorer::pickSurfaceDestination(camera, *flatPoint, aspectRatio) : std::nullopt;
    std::printf("[planet-event-map] clusters: distant=%zu nearby=%zu; round trips globe=%.3g flat=%.3g\n",
                distant.size(), nearby.size(), globePicked ? glm::length(*globePicked - second.surfaceDirection) : -1.0,
                flatPicked ? glm::length(*flatPicked - farSide.surfaceDirection) : -1.0);
    return distant.size() == 1 && distant.front().events.size() == 3 && nearby.size() == 2 &&
           nearby.front().events.size() == 2 && nearby.front().events[0] == &first &&
           nearby.front().events[1] == &overlap && globePicked &&
           glm::length(*globePicked - second.surfaceDirection) < 1e-5 && flatPicked &&
           glm::length(*flatPicked - farSide.surfaceDirection) < 1e-5;
}

} // namespace

bool verifyPlanetEventMap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::planetEvent;
    using namespace engine::surfaceExplorer;
    constexpr double surfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
    constexpr float density = 2.0f;
    constexpr input::DesktopViewport viewport{800, 600, 1600, 1200};
    constexpr float aspectRatio = 4.0f / 3.0f;

    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, surfaceRadiusMeters);
    auto secularState = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}, grid);
    const auto emptyOriginEvents = readTectonicPlanetEvents(secularState);

    // Populate a synthetic multi-boundary L=4 tectonic + elevation step scenario at edge 0.
    secularState.tectonicPlates.plateTectonicsOnsetAgeYears = 12.5e6;
    const auto& primaryEdge = grid->edges.front();
    secularState.cells[primaryEdge.firstCellIndex].thermalLithosphereThicknessMeters = 45'000.0;
    secularState.cells[primaryEdge.secondCellIndex].thermalLithosphereThicknessMeters = 55'000.0;
    secularState.tectonicPlates.edges[0U] = {
        .damage = 0.85,
        .stressPascals = 60.0e6,
        .yieldStrengthPascals = 35.0e6,
        .boundaryKind = simulation::tectonicPlates::PlateBoundaryKind::Convergent,
        .normalConvergenceMetersPerSecond = 0.05 / simulation::chronology::secondsPerJulianYear,
        .tangentialSlipMetersPerSecond = 0.0,
    };
    secularState.crust.edges[0U].boundaryRole = simulation::crustEvolution::CrustBoundaryRole::OceanicSubduction;
    auto relief = buildPlanetarySurfaceRelief(grid);
    relief.cellColumns[primaryEdge.secondCellIndex] = makeSurfaceVoxelColumn(2.5);
    refreshPlanetarySurfaceReliefBounds(relief);

    const auto tectonicEvents = readTectonicPlanetEvents(secularState, &relief);
    auto collisionState = secularState;
    collisionState.crust.edges[0U].boundaryRole = simulation::crustEvolution::CrustBoundaryRole::ContinentalCollision;
    const auto collisionEvents = readTectonicPlanetEvents(collisionState, &relief);
    auto sutureState = secularState;
    sutureState.crust.edges[0U].boundaryRole = simulation::crustEvolution::CrustBoundaryRole::StationarySuture;
    const auto sutureEvents = readTectonicPlanetEvents(sutureState, &relief);
    const bool source = emptyOriginEvents.empty() && tectonicEvents.size() >= 2U &&
                        tectonicEvents[0U].kind == PlanetEventKind::CrustFracture &&
                        tectonicEvents[0U].title == "Convergent subduction zone" && !collisionEvents.empty() &&
                        collisionEvents[0U].title == "Continental collision orogen" && !sutureEvents.empty() &&
                        sutureEvents[0U].title == "Convergent plate boundary" &&
                        !tectonicEvents[0U].occurredAtSeconds.has_value() &&
                        tectonicEvents[0U].depthMeters == 50'000.0 &&
                        std::abs(tectonicEvents[0U].displacementMeters - 0.05) < 1.0e-12 &&
                        std::abs(tectonicEvents[0U].surfaceVoxelStepMeters - 2.5) < 1.0e-12;
    if (!source) {
        return false;
    }

    const glm::dvec3 primaryDirection = tectonicEvents[0U].surfaceDirection;
    const std::vector<PlanetEvent> clusteredEvents{
        tectonicEvents[0U],
        PlanetEvent{
            .identifier = "tectonic-edge-0-transform",
            .kind = PlanetEventKind::CrustFracture,
            .title = "Transform fault",
            .surfaceDirection = primaryDirection,
            .occurredAtSeconds = tectonicEvents[0U].occurredAtSeconds,
            .depthMeters = 62'000.0,
            .displacementMeters = 0.04,
            .surfaceVoxelStepMeters = 0.0,
        },
        PlanetEvent{
            .identifier = "surface-edge-0-step",
            .kind = PlanetEventKind::TerrainMovement,
            .title = "Surface elevation step",
            .surfaceDirection = primaryDirection,
            .occurredAtSeconds = std::nullopt,
            .depthMeters = 0.0,
            .displacementMeters = 2.5,
            .surfaceVoxelStepMeters = 2.5,
        },
    };
    const std::vector<PlanetEvent> syntheticSubVoxel{
        {"small", PlanetEventKind::TerrainMovement, "Small", primaryDirection, {}, 0.0, 0.004, 0.0}};
    if (queryPlanetEvents(syntheticSubVoxel, 0.001, {}, false).size() != 1U ||
        !queryPlanetEvents(syntheticSubVoxel, surfaceVoxelHeightMeters, {}, true).empty()) {
        return false;
    }

    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, density,
                              "ui/planet-surface.rml") ||
        !inspector.initializePlanetEventControls()) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context ? context->GetDocument(0) : nullptr;
    if (!document) {
        return false;
    }
    SurfaceNavigation navigation{.opened = true};
    PlanetSurfaceInput controls;
    auto explorer = placeSurfaceExplorer(-primaryDirection);
    centerSurfaceNavigationOn(navigation.camera, -primaryDirection, aspectRatio);
    const render::world::PlanetSurfaceMap map{};
    const auto mode = engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
    const auto publishReading = [&](std::span<const PlanetEvent> reading, double frameDeltaSeconds = 0.0) {
        inspector.publishPlanetMap(navigation.opened, mode, map, 0U);
        inspector.publishPlanetEvents(navigation.opened, navigation.camera, reading, frameDeltaSeconds);
        context->Update();
    };
    const auto publish = [&](double frameDeltaSeconds = 0.0) {
        publishReading(clusteredEvents, frameDeltaSeconds);
    };
    const auto clickElement = [&](Rml::Element* element, bool rotateBetweenPressAndRelease = false) {
        if (!element) {
            return false;
        }
        const auto center = (element->GetAbsoluteOffset(Rml::BoxArea::Border) +
                             0.5f * element->GetBox().GetSize(Rml::BoxArea::Border)) /
                            density;
        SDL_Event down{.type = SDL_EVENT_MOUSE_BUTTON_DOWN};
        down.button.button = SDL_BUTTON_LEFT;
        down.button.x = center.x;
        down.button.y = center.y;
        const bool consumed = handleSurfaceNavigation(down, nullptr, viewport, inspector, navigation, controls,
                                                      explorer, surfaceRadiusMeters);
        if (rotateBetweenPressAndRelease) {
            const auto oldPosition = element->GetAbsoluteOffset(Rml::BoxArea::Border);
            navigation.camera.orbitalAzimuthRadians += 0.008f;
            publish();
            auto* movedPin = document->GetElementById("planet-event-pin-0");
            if (movedPin != element || movedPin->GetAbsoluteOffset(Rml::BoxArea::Border) == oldPosition) {
                return false;
            }
        }
        return consumed && !navigation.pressedAt && inspector.processMouseButtonUp(center.x, center.y, 0);
    };
    const auto click = [&](const char* identifier) {
        return clickElement(document->GetElementById(identifier));
    };

    publish();
    const bool removedLegacyControls = document->GetElementById("planet-event-focus") == nullptr &&
                                       document->GetElementById("planet-event-threshold-0") == nullptr;
    const bool panelInterceptsClicks = clickElement(document->GetElementById("planet-event-panel")->GetChild(0));
    if (!click("planet-event-fractures")) {
        return false;
    }
    publish(0.10);
    const bool debouncedBeforeSecondClick = !inspector.takePlanetEventMapAction().has_value();
    if (!click("planet-event-movement")) {
        return false;
    }
    publish(0.15);
    const bool debouncedAfterReset = !inspector.takePlanetEventMapAction().has_value();
    publish(0.15);
    const auto focus = inspector.takePlanetEventMapAction();
    if (document->GetElementById("planet-event-pin-0") || !focus || focus->kind != PlanetEventMapAction::Kind::Focus) {
        return false;
    }
    const bool focused = removedLegacyControls && debouncedBeforeSecondClick && debouncedAfterReset &&
                         !applyPlanetEventMapAction(*focus, clusteredEvents, nullptr, navigation, controls, explorer,
                                                    surfaceRadiusMeters, aspectRatio) &&
                         navigation.opened;
    publish();
    auto* pin = document->GetElementById("planet-event-pin-0");
    if (!pin || pin->GetInnerRML() != "3" || !clickElement(pin, true)) {
        return false;
    }
    publish();
    if (!click("planet-event-detail-1")) {
        return false;
    }
    publish();
    auto* popup = document->GetElementById("planet-event-popup");
    const auto verticallySeparated = [](Rml::Element* upper, Rml::Element* lower) {
        if (!upper || !lower) {
            return false;
        }
        const float upperBottom =
            upper->GetAbsoluteOffset(Rml::BoxArea::Border).y + upper->GetBox().GetSize(Rml::BoxArea::Border).y;
        return lower->GetAbsoluteOffset(Rml::BoxArea::Border).y > upperBottom;
    };
    const auto details = popup->GetInnerRML();
    const bool popupInterceptsClicks = clickElement(popup->GetChild(0)) && !inspector.takePlanetEventMapAction();
    const bool panelInput = panelInterceptsClicks && popupInterceptsClicks;
    const bool selection =
        details.find("Transform fault") != std::string::npos && details.find("Onset age") == std::string::npos &&
        details.find("Lithosphere depth") != std::string::npos && details.find("62.0 km") != std::string::npos &&
        details.find("Annual slip") != std::string::npos && details.find("4.00 cm/yr") != std::string::npos &&
        verticallySeparated(popup->GetChild(0), popup->GetChild(1)) &&
        verticallySeparated(popup->GetChild(2), document->GetElementById("planet-event-visit"));
    const bool independent = document->GetElementById("overlay-thermal-state")->IsClassSet("is-active") &&
                             document->GetElementById("planet-event-fractures")->IsClassSet("is-active") &&
                             document->GetElementById("planet-event-movement")->IsClassSet("is-active");
    if (!click("planet-event-pin-0")) {
        return false;
    }
    publish();
    if (!click("planet-event-detail-2")) {
        return false;
    }
    publish();
    const auto stepLabel = std::format("{:.4f} m", std::abs(clusteredEvents[2U].surfaceVoxelStepMeters));
    const bool reselection = popup->GetChild(0)->GetInnerRML() == "Surface elevation step" &&
                             popup->GetChild(1)->GetChild(0)->GetInnerRML() == "Height" &&
                             popup->GetChild(1)->GetChild(1)->GetInnerRML() == stepLabel &&
                             verticallySeparated(popup->GetChild(0), popup->GetChild(1)) &&
                             verticallySeparated(popup->GetChild(1), document->GetElementById("planet-event-visit"));

    // Confirm sub-voxel movement events are filtered out while 1-voxel steps stay visible.
    std::vector<PlanetEvent> movementOnly{clusteredEvents[2U]};
    movementOnly[0U].surfaceVoxelStepMeters = 0.004;
    publishReading(movementOnly);
    const bool hiddenBelowOneVoxel = !document->GetElementById("planet-event-pin-0");
    movementOnly[0U].surfaceVoxelStepMeters = surfaceVoxelHeightMeters;
    publishReading(movementOnly);
    const bool threshold = hiddenBelowOneVoxel && document->GetElementById("planet-event-pin-0");

    publish();
    if (!click("planet-event-pin-0")) {
        return false;
    }
    publish();
    if (!click("planet-event-detail-1")) {
        return false;
    }
    publish();
    if (!click("planet-event-visit")) {
        return false;
    }
    const auto visit = inspector.takePlanetEventMapAction();
    const bool traveled =
        visit && visit->kind == PlanetEventMapAction::Kind::Visit &&
        applyPlanetEventMapAction(*visit, clusteredEvents, nullptr, navigation, controls, explorer, surfaceRadiusMeters,
                                  aspectRatio) &&
        !navigation.opened &&
        surfaceRadiusMeters * glm::length(surfaceExplorerDirection(explorer, surfaceRadiusMeters) - primaryDirection) <
            1.0;

    const bool zoom = verifiesZoomAndProjection();
    const bool passed =
        focused && selection && reselection && threshold && independent && panelInput && traveled && zoom;
    std::printf("[planet-event-map] %s | focus=%d details=%d reselect=%d threshold=%d independent=%d panel input=%d "
                "visit=%d zoom and projections=%d\n",
                passed ? "PASS" : "FAIL", focused, selection, reselection, threshold, independent, panelInput, traveled,
                zoom);
    return passed;
}

} // namespace derivean::application::test
