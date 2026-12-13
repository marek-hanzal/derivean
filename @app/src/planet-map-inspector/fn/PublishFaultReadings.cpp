#include "ui/service/DiagnosticHud.hpp"

#include "fault-map/fn/FaultAppearance.hpp"
#include "planet-map-inspector/fn/PublishMaterialLegend.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <cmath>
#include <format>
#include <numbers>
#include <string>

namespace derivean::application::ui {
namespace {

std::string colorKey(glm::vec3 color, const char* label) {
    return std::format("<span class=\"metric-value\"><span class=\"fault-stroke\" style=\"background-color: {};\"/>"
                       "{}</span>",
                       mapColorCode(color), label);
}

std::string formatExtent(double meters) {
    return meters >= 1000. ? std::format("{:.6g} km", meters / 1000.) : std::format("{:.6g} m", meters);
}

std::string signedSlip(double meters) {
    return meters == 0. ? "0 m" : std::format("{:+.5g} m", meters);
}

std::string describeSection(const simulation::planet::FaultTrace& trace, bool intersects) {
    const auto* cause = trace.tensileFailure ? (trace.shearFailure ? "Tension + shear" : "Tension")
                                             : (trace.shearFailure ? "Shear" : "Trace");
    world::Vector3Double east, north;
    world::computeGeographicEastNorthTangents(trace.frame.axes[2], east, north);
    const auto along = trace.frame.axes[1];
    const double radians = std::atan2(computeDotProduct(along, east), computeDotProduct(along, north));
    const auto bearing = (std::lround(180. * radians / std::numbers::pi) + 360) % 360;
    return std::format("<div class=\"fault-section\">"
                       "<div class=\"metric-value\" style=\"color: {};\">#{} · {} · {}</div>"
                       "<div class=\"metric-value\">Base {} · Length {}</div>"
                       "<div class=\"metric-value\">Opening {:.5g} m · Path {:.5g} m</div>"
                       "<div class=\"metric-value\">Along {} · Up {} · Strike {}°</div></div>",
                       mapColorCode(render::world::faultColor(trace)), trace.markerIndex, cause,
                       intersects ? "In cut" : "Outside cut", formatExtent(trace.depthMeters),
                       formatExtent(trace.lengthMeters), trace.openingMeters, trace.accumulatedSlipMeters,
                       signedSlip(trace.strikeSlipMeters), signedSlip(trace.verticalSlipMeters), bearing);
}

} // namespace

void DiagnosticHud::publishFaultReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell) {
    using namespace render::world;
    const auto& survey = *map.faultSurvey;
    const auto text = [this](const char* identifier, const std::string& value) {
        setDocumentElementText(*document_, identifier, value.c_str());
    };
    if (displayedFaultSurvey_.lock() != map.faultSurvey) {
        text("fault-key", colorKey(openFaultColor, "Open") + colorKey(slippedFaultColor, "Slip") +
                              colorKey(openSlippedFaultColor, "Both") + colorKey(closedFaultColor, "Closed · no slip"));
        const double scale = faultScaleMeters(survey);
        text("fault-scale", survey.traces.empty() ? "No traces at this time"
                            : scale == 0.
                                ? "All traces closed · no slip"
                                : std::format("Width · larger of opening and slip path · 0 to {:.5g} m", scale));
    } else if (displayedFaultCell_ == cell && displayedFaultDepthMeters_ == map.volumeDepthMeters &&
               cell < map.surfaceHeight.values.size() &&
               displayedFaultHeightMeters_ == map.surfaceHeight.values[cell]) {
        return;
    }
    text("surface-map-range", std::format("Reference depth {:.6g} m", map.volumeDepthMeters));
    const auto unavailable = [&] {
        displayedFaultSurvey_.reset();
        text("surface-map-minimum", "");
        text("surface-map-here", "No column reading");
        text("surface-map-maximum", "");
        text("probe-fault-sections", "Unavailable");
    };
    if (cell >= survey.tracesByCell.size()) {
        unavailable();
        return;
    }
    const double height = map.surfaceHeight.values[cell];
    const double localDepth = map.volumeDepthMeters + height;
    const auto& indices = survey.tracesByCell[cell];
    std::string sections;
    std::size_t count = 0;
    for (const auto index : indices) {
        if (index >= survey.traces.size()) {
            unavailable();
            return;
        }
        const auto& trace = survey.traces[index];
        // Compare in reference coordinates so selecting either exact endpoint
        // does not round the depth back outside an inclusive section.
        const bool intersects = map.volumeDepthMeters >= -height && map.volumeDepthMeters <= trace.depthMeters - height;
        count += intersects;
        sections += describeSection(trace, intersects);
    }
    text("surface-map-minimum", std::format("Cell {}", cell));
    text("surface-map-here", localDepth == 0. ? "At surface"
                                              : std::format("{:.6g} m {} surface", std::abs(localDepth),
                                                            localDepth < 0. ? "above" : "below"));
    text("surface-map-maximum", std::format("Cut {}/{}", count, indices.size()));
    text("probe-fault-sections", sections.empty() ? "<div class=\"metric-label\">No traces in column</div>" : sections);
    displayedFaultSurvey_ = map.faultSurvey;
    displayedFaultCell_ = cell;
    displayedFaultDepthMeters_ = map.volumeDepthMeters;
    displayedFaultHeightMeters_ = height;
}

} // namespace derivean::application::ui
