#include "ui/map/fn/MapPresentation.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "planet/map/fn/MapMarker.hpp"
#include "planet/schema/PlanetFrame.hpp"
#include "ui/planet/fn/Elements.hpp"
#include <format>
#include <numbers>

namespace derivean::application::ui {
namespace {
const char* observerLabel(const MapMarker& marker) {
    switch (marker.visibility) {
    case MapVisibility::visible:
        return marker.headingRadians ? "Your position" : "Your position · No projected heading";
    case MapVisibility::occluded:
        return "Position hidden by terrain";
    case MapVisibility::outside:
        return "Position outside view";
    case MapVisibility::section:
        return "S for globe";
    case MapVisibility::noSurface:
        return "No surface on this radius";
    case MapVisibility::unavailable:
        return "Position unavailable";
    }
    return "Position unavailable";
}
} // namespace

void displayMap(Rml::ElementDocument& document, const PlanetFrame& frame) {
    const bool active = frame.mapObserver && frame.projection && frame.status.snapshot;
    show(document, "mapOverlay", active);
    show(document, "crosshair", frame.localTerrain && frame.localTerrain->flight && frame.localTerrain->flightTerrain);
    const auto& selection = frame.view.selection;
    show(document, "flyHere",
         active && !frame.view.section && frame.projection->marker && selection && selection->surfaceRay &&
             selection->positionMeters == selection->anchorMeters);
    if (!active) {
        return;
    }
    auto& button = element(document, "localTerrain");
    button.SetClass("inactive", false);
    button.SetClass("chosen", true);
    label(document, "localTerrain", "Return [Tab]");
    const auto& snapshot = *frame.status.snapshot;
    const auto marker = projectMapObserver(planetSource(snapshot), *frame.projection, *frame.mapObserver);
    label(document, "mapStatus",
          std::format("Map · Revision {} · {}{}", snapshot.sample->matter->fields->revision, observerLabel(marker),
                      marker.insideMatter ? " · Inside matter" : ""));
    show(document, "observer", marker.visibility == MapVisibility::visible);
    if (marker.visibility != MapVisibility::visible) {
        return;
    }
    // The overlay is a child of the stage, already translated by the submitted viewport origin.
    auto& observer = element(document, "observer");
    observer.SetProperty("left", std::format("{}px", marker.location.horizontal * frame.viewport.w));
    observer.SetProperty("top", std::format("{}px", marker.location.vertical * frame.viewport.h));
    show(document, "heading", marker.headingRadians.has_value());
    const double degrees = marker.headingRadians.value_or(0) * 180 / std::numbers::pi;
    observer.SetProperty("transform", std::format("rotate({:.6f}deg)", degrees));
}
} // namespace derivean::application::ui
