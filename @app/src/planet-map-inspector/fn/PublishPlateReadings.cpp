#include "ui/service/DiagnosticHud.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "planet-map-inspector/fn/PublishMaterialLegend.hpp"
#include "plate-map/fn/PlateAppearance.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <string>

namespace derivean::application::ui {
namespace {

using simulation::planet::PlateSurvey;
using world::Vector3Double;

std::string bearing(Vector3Double up, Vector3Double tangent) {
    Vector3Double east, north;
    world::computeGeographicEastNorthTangents(up, east, north);
    const auto angle = std::atan2(computeDotProduct(tangent, east), computeDotProduct(tangent, north));
    return std::format("{:03}°", (std::lround(180. * angle / std::numbers::pi) + 360) % 360);
}

std::string horizontal(Vector3Double up, Vector3Double velocity, const char* unit = "") {
    const double speed = computeVectorLength(velocity);
    return speed > 0. ? std::format("{:.4g}{} at {}", speed, unit, bearing(up, velocity)) : std::format("0{}", unit);
}

std::string signedRate(double value) {
    return value == 0. ? "0" : std::format("{:+.4g}", value);
}

std::string describeLayer(Vector3Double direction, const simulation::planet::PlateLayerMotion& layer) {
    return std::format("{} · Up {}", horizontal(direction, layer.tangentVelocityMetersPerSecond),
                       signedRate(layer.outwardVelocityMetersPerSecond));
}

std::string layerComparison(const render::world::PlanetSurfaceMap& map, std::size_t cell) {
    const auto& survey = *map.mantleFlow->plateSurvey;
    const auto up = map.grid->cellDirections[cell];
    const auto& surface = render::world::plateSurface(survey)[cell];
    std::string cut = "Cut · No silicate at this depth";
    // The displaced boundary may leave some columns empty. Read the actual slice owner,
    // never the initial velocity used by Mantle flow or an extrapolated nearest layer.
    if (render::world::hasMantleLayers(map) && std::isfinite(map.radialVelocity.values[cell])) {
        const auto layer = map.mantleLayerIndices[cell];
        const auto index = layer * survey.columns.size() + cell;
        if (index < survey.layers.size()) {
            const auto& sample = survey.layers[index];
            const double sampleDepth = map.grid->planetRadiusMeters - sample.radiusMeters;
            cut = std::format("Layer {} · {}<br/>Sample depth {:.6g} m", layer, describeLayer(up, sample), sampleDepth);
        }
    }
    return std::format("Mean over {:.5g} s · Cut {:.6g} m<br/>Top · {}<br/>{}", map.mantleFlow->durationSeconds,
                       map.volumeDepthMeters, describeLayer(up, surface), cut);
}

std::string regionName(const simulation::planet::PlateColumn& column) {
    return column.region ? std::format("Region {}", *column.region) : "Unconnected";
}

std::string describeContacts(const PlateSurvey& survey, std::size_t cell) {
    using namespace render::world;
    std::string active;
    std::string remaining;
    for (const auto index : survey.columns[cell].interfaces) {
        if (index >= survey.interfaces.size()) {
            return "Invalid contact";
        }
        const auto& contact = survey.interfaces[index];
        const auto& edge = contact.edge;
        if (edge.first >= survey.columns.size() || edge.second >= survey.columns.size() ||
            (edge.first != cell && edge.second != cell)) {
            return "Invalid contact";
        }
        const auto up = contact.geometry.up;
        const auto& motion = contact.motion;
        const auto stroke = plateBoundary(survey, contact);
        const auto label = stroke ? std::format(" · <span style=\"color: {};\">{}</span>",
                                                mapColorCode(plateBoundaryColors[stroke]), plateBoundaryLabels[stroke])
                                  : std::string{};
        // Always list the two velocities in MantleEdge order, including from the second cell.
        (stroke ? active : remaining) +=
            std::format("<div class=\"metric-value\">Edge {} · {} to {}{}<br/>"
                        "{} · {}<br/>{} · {}<br/>"
                        "Normal {} · Slip {}</div>",
                        index, edge.first, edge.second, label, regionName(survey.columns[edge.first]),
                        horizontal(up, motion.firstVelocityMetersPerSecond), regionName(survey.columns[edge.second]),
                        horizontal(up, motion.secondVelocityMetersPerSecond),
                        signedRate(motion.separationMetersPerSecond), signedRate(motion.slidingMetersPerSecond));
    }
    return "<div class=\"metric-label\">Second minus first · + apart, − together<br/>+ slip along up × first-to-second "
           "normal</div>" +
           active + remaining;
}

std::string markerMotion(const render::world::PlanetSurfaceMap& map, std::size_t cell) {
    const auto& flow = *map.mantleFlow;
    const auto& grid = *map.grid;
    const auto& offsets = flow.plateSurvey->markerOffsets;
    const auto& indices = flow.plateSurvey->markerIndices;
    if (!flow.openingFaults || !flow.faults || flow.openingFaults->markers.size() != grid.totalCellCount ||
        flow.faults->markers.size() != grid.totalCellCount || offsets.size() != std::size_t(grid.totalCellCount) + 1 ||
        offsets[cell] > offsets[cell + 1] || offsets[cell + 1] > indices.size()) {
        return "Contact history unavailable";
    }
    std::string result;
    for (auto position = offsets[cell]; position < offsets[cell + 1]; ++position) {
        const auto index = indices[position];
        if (index >= grid.totalCellCount) {
            return "Invalid contact history";
        }
        const auto& before = flow.openingFaults->markers[index];
        const auto& after = flow.faults->markers[index];
        if (!(after.lengthMeters > 0.) || locateSurfaceCell(grid, after.direction) != cell) {
            return "Invalid contact history";
        }
        if (before.lengthMeters == 0.) {
            result += std::format("Marker #{} · New in cell {}<br/>", index, cell);
            continue;
        }
        const auto from = locateSurfaceCell(grid, before.direction);
        if (from >= grid.totalCellCount) {
            return "Invalid contact history";
        }
        // Shortest arc between the two recorded directions on the reference sphere, not path length.
        const auto difference = subtractVectors(after.direction, before.direction);
        const auto across = computeVectorLength(computeCrossProduct(before.direction, difference));
        const auto angle = std::atan2(across, computeDotProduct(before.direction, after.direction));
        const auto heading = across > 0. ? " at " + bearing(before.direction, difference) : std::string{};
        result += std::format("Marker #{} · Cell {} to {}<br/>Surface offset {:.5g} m{}<br/>", index, from, cell,
                              grid.planetRadiusMeters * angle, heading);
    }
    return result.empty() ? "No material marker in this column" : result;
}

std::string boundaryKey() {
    using namespace render::world;
    std::string key = "<span class=\"metric-label\">Dominant</span>";
    for (std::size_t index = 1; index < plateBoundaryColors.size(); ++index) {
        key += std::format("<span class=\"metric-value\"><span class=\"fault-stroke\" style=\"background-color: {};\"/>"
                           "{}</span>",
                           mapColorCode(plateBoundaryColors[index]), plateBoundaryLabels[index]);
    }
    return key;
}

} // namespace

void DiagnosticHud::publishPlateReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell) {
    const auto& survey = *map.mantleFlow->plateSurvey;
    const auto text = [this](const char* identifier, const std::string& value) {
        setDocumentElementText(*document_, identifier, value.c_str());
    };
    const bool newFlow = displayedPlateFlow_.lock() != map.mantleFlow;
    if (newFlow) {
        const bool connected = std::ranges::any_of(survey.columns, [](const auto& column) {
            return column.region.has_value();
        });
        const auto peak = render::world::maximumPlateSpeed(survey);
        const auto scale = peak > 0. ? std::format("Arrow peak {:.3g} m/s", peak) : "No horizontal motion";
        text("plate-scale",
             std::format("{} · {}", connected ? "Region colors · Gray unconnected" : "No coherent regions", scale));
        text("plate-key", connected ? boundaryKey() : "<span class=\"metric-label\">No plate boundaries</span>");
    } else if (displayedPlateCell_ == cell && displayedPlateDepthMeters_ == map.volumeDepthMeters) {
        return;
    }
    text("surface-map-range", std::format("Probe depth {:.6g} m", map.volumeDepthMeters));
    if (cell >= survey.columns.size()) {
        displayedPlateFlow_.reset();
        text("surface-map-minimum", "");
        text("surface-map-here", "No column reading");
        text("surface-map-maximum", "");
        text("plate-motion", "");
        text("plate-contacts", "");
        text("plate-markers", "");
        return;
    }
    const auto& surface = render::world::plateSurface(survey)[cell];
    text("surface-map-minimum", std::format("Cell {}", cell));
    text("surface-map-here", regionName(survey.columns[cell]));
    text("surface-map-maximum",
         horizontal(map.grid->cellDirections[cell], surface.tangentVelocityMetersPerSecond, " m/s"));
    text("plate-motion", layerComparison(map, cell));
    if (newFlow || displayedPlateCell_ != cell) {
        text("plate-contacts", describeContacts(survey, cell));
        text("plate-markers", markerMotion(map, cell));
    }
    displayedPlateFlow_ = map.mantleFlow;
    displayedPlateCell_ = cell;
    displayedPlateDepthMeters_ = map.volumeDepthMeters;
}

} // namespace derivean::application::ui
