#include "planet-event-map/fn/FormatPlanetEventDetail.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"

#include <cmath>
#include <format>

namespace derivean::application {

std::string formatPlanetEventDetail(const engine::planetEvent::PlanetEvent& event) {
    std::string details = std::format("<div class='panel-heading'>{}</div>", event.title);
    const auto appendReading = [&](std::string_view label, const std::string& value) {
        details += std::format("<div class='metric-row'><span class='metric-label'>{}</span>"
                               "<span class='metric-value'>{}</span></div>",
                               label, value);
    };
    if (event.occurredAtSeconds) {
        appendReading("Fractured at", std::format("{:.2f} yr", *event.occurredAtSeconds / orbit::secondsPerJulianYear));
    }
    if (event.depthMeters && *event.depthMeters > 0.0) {
        appendReading("Depth at fracture", std::format("{:.2f} m", *event.depthMeters));
    }
    const auto stepLabel =
        event.kind == engine::planetEvent::PlanetEventKind::TerrainMovement ? "Height" : "Surface step";
    appendReading(stepLabel, std::format("{:.4f} m", std::abs(event.surfaceVoxelStepMeters)));
    details += "<div class='time-jump-group planet-event-actions'>"
               "<button id='planet-event-visit' class='time-jump-button'>Go to surface</button>"
               "<button id='planet-event-close' class='time-jump-button'>Close</button></div>";
    return details;
}

} // namespace derivean::application
