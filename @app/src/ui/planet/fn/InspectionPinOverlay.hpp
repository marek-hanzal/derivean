#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-view/fn/ProjectPlanetMapMarker.hpp"
#include "planet-view/schema/View.hpp"
#include "ui/planet/fn/Elements.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <format>
#include <optional>
#include <string>

namespace derivean::application::ui {

[[nodiscard]] inline std::optional<engine::planetView::ProjectedPlanetMapMarker> projectInspectionSelectionPin(
    const engine::planetView::View& view, double stageWidthLogical, double stageHeightLogical) noexcept {
    if (!view.selection.has_value() || !(stageWidthLogical > 0.0) || !(stageHeightLogical > 0.0)) {
        return std::nullopt;
    }
    const core::Vector3Double unitDirection = view.selection->surfaceDirectionUnit;
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(unitDirection);
    const auto projectionContext = engine::planetView::buildPlanetMapMarkerProjectionContext(
        view, stageWidthLogical, stageHeightLogical, 0.0, 0.01);
    return engine::planetView::projectPlanetMapMarkerWithContext(
        projectionContext, unitDirection, geographic.latitudeDegrees, geographic.longitudeDegrees);
}

[[nodiscard]] inline bool renderInspectionPinLayer(Rml::ElementDocument& document, const engine::planetView::View& view,
                                                   double stageWidthLogical, double stageHeightLogical, bool visible) {
    const auto projected =
        visible ? projectInspectionSelectionPin(view, stageWidthLogical, stageHeightLogical) : std::nullopt;
    const bool showPin = projected.has_value();
    show(document, "inspectionPinLayer", showPin);
    if (!showPin) {
        markup(document, "inspectionPinLayer", "");
        return false;
    }
    const double horizontalPixels = std::round(projected->screenHorizontalPixels * 2.0) * 0.5;
    const double verticalPixels = std::round(projected->screenVerticalPixels * 2.0) * 0.5;
    const std::string content =
        std::format("<button id='inspectionPin' class='inspectionPin single' style='left:{:.1f}dp;top:{:.1f}dp;'>"
                    "<div class='inspectionPinDrop'><div class='inspectionPinCore'></div></div>"
                    "</button>",
                    horizontalPixels, verticalPixels);
    markup(document, "inspectionPinLayer", content);
    return true;
}

} // namespace derivean::application::ui
