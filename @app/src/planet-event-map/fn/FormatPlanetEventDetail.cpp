#include "planet-event-map/fn/FormatPlanetEventDetail.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"

#include <cmath>
#include <format>

namespace derivean::application {

std::string formatPlanetEventDetail(const engine::planetEvent::PlanetEvent& event) {
    std::string details = std::format("<div class='panel-heading'>{}</div>", event.title);
    if (event.occurredAtSeconds) {
        details += std::format("<div>Fractured at {:.2f} yr</div>", *event.occurredAtSeconds / orbit::secondsPerJulianYear);
    }
    if (event.depthMeters && *event.depthMeters > 0.0) {
        details += std::format("<div>{:.2f} m below the surface at fracture</div>", *event.depthMeters);
    }
    details += std::format("<div>Surface step {:.4g} m</div>", std::abs(event.surfaceVoxelStepMeters));
    details += "<div class='time-jump-group'>"
        "<button id='planet-event-visit' class='time-jump-button'>Go to surface</button>"
        "<button id='planet-event-close' class='time-jump-button'>Close</button></div>";
    return details;
}

} // namespace derivean::application
