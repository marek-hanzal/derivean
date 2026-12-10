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
        const double ageYears = *event.occurredAtSeconds / orbit::secondsPerJulianYear;
        if (ageYears >= 1.0e6) {
            appendReading("Onset age", std::format("{:.2f} Myr", ageYears * 1.0e-6));
        } else if (ageYears >= 1.0e3) {
            appendReading("Onset age", std::format("{:.2f} kyr", ageYears * 1.0e-3));
        } else {
            appendReading("Onset age", std::format("{:.2f} yr", ageYears));
        }
    }
    if (event.depthMeters && *event.depthMeters > 0.0) {
        if (*event.depthMeters >= 1000.0) {
            appendReading("Lithosphere depth", std::format("{:.1f} km", *event.depthMeters * 1.0e-3));
        } else {
            appendReading("Lithosphere depth", std::format("{:.2f} m", *event.depthMeters));
        }
    }
    if (event.kind == engine::planetEvent::PlanetEventKind::TerrainMovement) {
        appendReading("Height", std::format("{:.4f} m", std::abs(event.surfaceVoxelStepMeters)));
    } else if (std::abs(event.surfaceVoxelStepMeters) > 0.0) {
        appendReading("Surface step", std::format("{:.4f} m", std::abs(event.surfaceVoxelStepMeters)));
    } else {
        appendReading("Annual slip", std::format("{:.2f} cm/yr", std::abs(event.displacementMeters) * 100.0));
    }
    details += "<div class='time-jump-group planet-event-actions'>"
               "<button id='planet-event-visit' class='time-jump-button'>Go to surface</button>"
               "<button id='planet-event-close' class='time-jump-button'>Close</button></div>";
    return details;
}

} // namespace derivean::application
