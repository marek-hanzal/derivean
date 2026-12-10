#include "GpuContractTests.hpp"
#include "SharedPlanetCoolingFixture.hpp"

#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "planet-event-cluster/fn/ClusterPlanetEvents.hpp"
#include "planet-event-navigation/fn/ApplyPlanetEventMapAction.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <format>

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
    camera.orbitalFlatCenterLonRadians = 3.13f;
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
    using namespace simulation::postImpact;
    constexpr float density = 2.0f;
    constexpr input::DesktopViewport viewport{800, 600, 1600, 1200};
    constexpr float aspectRatio = 4.0f / 3.0f;
    const auto& cooling = sharedHundredThousandYearCooling();
    if (!cooling) {
        return false;
    }
    SurfaceRelief relief{};
    relief.regions = buildRegionalSurfaceRelief(*cooling, surfaceRadiusMeters);
    const auto events = readRegionalLidEvents(*cooling, *relief.regions, surfaceRadiusMeters);
    const auto syntheticSubVoxel = events.empty() ? std::vector<PlanetEvent>{}
                                                  : std::vector<PlanetEvent>{{"small",
                                                                              PlanetEventKind::TerrainMovement,
                                                                              "Small",
                                                                              events.front().surfaceDirection,
                                                                              {},
                                                                              0.0,
                                                                              0.004,
                                                                              0.0}};
    const bool source = relief.regions->lidDeformations.size() == 6 && events.size() == 18 &&
                        events[0].occurredAtSeconds && events[1].occurredAtSeconds &&
                        events[3].surfaceDirection == relief.regions->lidDeformations[1].up &&
                        events[3].surfaceDirection != events[0].surfaceDirection && events[0].depthMeters > 0.0 &&
                        events[1].depthMeters > events[0].depthMeters &&
                        queryPlanetEvents(syntheticSubVoxel, 0.001, {}, false).size() == 1 &&
                        queryPlanetEvents(syntheticSubVoxel, surfaceVoxelHeightMeters, {}, true).empty();
    if (!source) {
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
    auto explorer = placeSurfaceExplorer(-events.front().surfaceDirection);
    centerSurfaceNavigationOn(navigation.camera, -events.front().surfaceDirection, aspectRatio);
    const render::world::PlanetSurfaceMap map{};
    const auto mode = engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
    const auto publishReading = [&](std::span<const PlanetEvent> reading, double frameDeltaSeconds = 0.0) {
        inspector.publishPlanetMap(navigation.opened, mode, map, 0);
        inspector.publishPlanetEvents(navigation.opened, navigation.camera, reading, frameDeltaSeconds);
        context->Update();
    };
    const std::span primaryEvents{events.data(), std::size_t{3}};
    const auto publish = [&](double frameDeltaSeconds = 0.0) {
        publishReading(primaryEvents, frameDeltaSeconds);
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
                         !applyPlanetEventMapAction(*focus, events, nullptr, navigation, controls, explorer, relief,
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
    const auto stepLabel = std::format("{:.4f} m", std::abs(events[0].surfaceVoxelStepMeters));
    const bool popupInterceptsClicks = clickElement(popup->GetChild(0)) && !inspector.takePlanetEventMapAction();
    const bool panelInput = panelInterceptsClicks && popupInterceptsClicks;
    const bool selection = details.find("Deep crust fracture") != std::string::npos &&
                           details.find("Depth at fracture") != std::string::npos &&
                           details.find(stepLabel) != std::string::npos &&
                           verticallySeparated(popup->GetChild(0), popup->GetChild(1)) &&
                           verticallySeparated(popup->GetChild(3), document->GetElementById("planet-event-visit"));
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
    const bool reselection = popup->GetChild(0)->GetInnerRML() == "Surface step" &&
                             popup->GetChild(1)->GetChild(0)->GetInnerRML() == "Height" &&
                             popup->GetChild(1)->GetChild(1)->GetInnerRML() == stepLabel &&
                             verticallySeparated(popup->GetChild(0), popup->GetChild(1)) &&
                             verticallySeparated(popup->GetChild(1), document->GetElementById("planet-event-visit"));
    // Confirm sub-voxel movement events are filtered out automatically while 1-voxel steps stay visible.
    std::vector subVoxelEvents(primaryEvents.begin(), primaryEvents.end());
    for (auto& event : subVoxelEvents) {
        event.surfaceVoxelStepMeters = 0.004;
    }
    publishReading(subVoxelEvents);
    const bool hiddenBelowOneVoxel = !document->GetElementById("planet-event-pin-0");
    for (auto& event : subVoxelEvents) {
        event.surfaceVoxelStepMeters = surfaceVoxelHeightMeters;
    }
    publishReading(subVoxelEvents);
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
    const bool traveled = visit && visit->kind == PlanetEventMapAction::Kind::Visit &&
                          applyPlanetEventMapAction(*visit, events, nullptr, navigation, controls, explorer, relief,
                                                    surfaceRadiusMeters, aspectRatio) &&
                          !navigation.opened &&
                          surfaceRadiusMeters * glm::length(surfaceExplorerDirection(explorer, surfaceRadiusMeters) -
                                                            events.front().surfaceDirection) <
                              7.0;
    publish();
    bool visitedPerimeter = true;
    for (std::size_t edge = 0; edge < relief.regions->lidDeformations.size(); ++edge) {
        navigation.opened = true;
        const auto& event = events[edge * 3];
        const bool visited =
            applyPlanetEventMapAction({PlanetEventMapAction::Kind::Visit, event.identifier}, events, nullptr,
                                      navigation, controls, explorer, relief, surfaceRadiusMeters, aspectRatio);
        visitedPerimeter = visitedPerimeter && visited && !navigation.opened &&
                           surfaceRadiusMeters * glm::length(surfaceExplorerDirection(explorer, surfaceRadiusMeters) -
                                                             event.surfaceDirection) <
                               7.0;
    }
    const bool zoom = verifiesZoomAndProjection();
    const bool passed = focused && selection && reselection && threshold && independent && panelInput && traveled &&
                        visitedPerimeter && zoom;
    std::printf("[planet-event-map] %s | focus=%d details=%d reselect=%d threshold=%d independent=%d panel input=%d "
                "primary visit=%d perimeter visits=%d zoom and projections=%d\n",
                passed ? "PASS" : "FAIL", focused, selection, reselection, threshold, independent, panelInput, traveled,
                visitedPerimeter, zoom);
    return passed;
}

} // namespace derivean::application::test
