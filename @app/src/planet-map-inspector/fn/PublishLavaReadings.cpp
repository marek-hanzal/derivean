#include "ui/service/DiagnosticHud.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "lava-map/fn/LavaMap.hpp"
#include "planet-map-inspector/fn/PublishMapRamp.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <string>
#include <string_view>

namespace derivean::application::ui {
namespace {

using render::world::LavaMap;
using render::world::PlanetSurfaceMap;
using world::QuantityCount;

std::string mass(QuantityCount counts) {
    return std::format("{:.6g} kg", world::massKilograms({.mass = counts}));
}

std::string heat(QuantityCount counts) {
    return std::format("{:.6g} J", world::internalEnergyJoules({.internalEnergy = counts}));
}

std::string pulseCount(std::uint64_t count) {
    return std::format("{} {}", count, count == 1 ? "pulse" : "pulses");
}

std::string reading(std::string_view label, const std::string& value) {
    return std::format(R"(<div class="metric-row"><span class="metric-label">{}</span>)"
                       R"(<span class="metric-value">{}</span></div>)",
                       label, value);
}

std::string markerPosition(const PlanetSurfaceMap& map, std::uint32_t marker) {
    const auto location =
        simulation::sphere::computeGeographicCoordinatesDegrees(map.mantleFlow->faults->markers[marker].direction);
    return reading("Latitude", std::format("{:+.7f}°", location.latitudeDegrees)) +
           reading("Longitude", std::format("{:+.7f}°", location.longitudeDegrees));
}

// Report actual station centers. Neither the edge of a lobe nor a continuous flow front is sampled here.
std::string spread(const simulation::planet::LavaPulse& pulse) {
    const auto& stations = pulse.stationMass;
    const auto heaviest = std::max_element(stations.begin() + 1, stations.end());
    if (*heaviest <= 0) {
        return reading("Away from outlet", "No off-center deposit");
    }
    const auto index = static_cast<std::size_t>(heaviest - stations.begin()) - 1;
    const double radius = std::ldexp(world::firstLavaRadiusMeters, static_cast<int>(index / world::lavaSectors));
    const auto angle = 360 * (index % world::lavaSectors) / world::lavaSectors;
    return reading("Heaviest off-center site", mass(*heaviest)) +
           reading("Distance / angle", std::format("{} m / {}°", radius, angle)) +
           R"(<div class="metric-label">0° across the fissure · 90° along strike</div>)";
}

std::string lavaReading(const PlanetSurfaceMap& map, const LavaMap& survey, std::uint32_t cell) {
    const auto& column = survey.columns[cell];
    if (!column.pulses) {
        return R"(<div class="metric-label">No solidified lava markers in this cell</div>)";
    }
    const auto& flow = *map.mantleFlow;
    std::string result = std::format(R"(<div class="panel-heading">Solidified lava · Cell {} · {}</div>)", cell,
                                     pulseCount(column.pulses));
    result += reading("Cumulative mass", mass(column.depositedMass));
    result += reading("Added last interval", mass(column.intervalMass));
    result += reading(flow.closedIntervalInputCounts.empty() ? "Partial interval" : "Closed interval",
                      std::format("{:.6g} s", flow.durationSeconds));
    if (flow.closedIntervalInputCounts.empty()) {
        result += R"(<div class="metric-label">Includes an estimate for this partial interval.</div>)";
    }
    for (std::size_t index = 0; index < flow.lavaPulses.size(); ++index) {
        const auto& pulse = flow.lavaPulses[index];
        if (survey.markerCells[pulse.markerIndex] != cell) {
            continue;
        }
        result += std::format(R"(<div class="panel-heading">Last interval · Marker #{}{}</div>)", pulse.markerIndex,
                              column.largestPulseIndex == index ? " · Ring" : "");
        result += markerPosition(map, pulse.markerIndex);
        result += reading("Cooled pulse", mass(pulse.delivered.mass));
        result += reading("Outlet height from R", formatSurfaceHeight(pulse.outletHeightMeters));
        result += reading("Pulse duration", std::format("{:.6g} s", pulse.durationSeconds));
        result += reading("Fissure floor", mass(pulse.floorMass));
        result += reading("Fissure roof", mass(pulse.roofMass));
        result += reading("Drained", mass(pulse.drainedMass));
        result += reading("Outlet station", mass(pulse.stationMass.front()));
        result += spread(pulse);
        result += reading("Heat to ground", heat(pulse.conductedEnergy));
        result += reading("Radiated to space", heat(pulse.emittedEnergy));
    }
    for (const auto& deposit : map.inventory->magma.lava) {
        if (survey.markerCells[deposit.markerIndex] != cell) {
            continue;
        }
        result += std::format(R"(<div class="panel-heading">Total · Marker #{} · {}</div>)", deposit.markerIndex,
                              pulseCount(deposit.pulses));
        result += markerPosition(map, deposit.markerIndex);
        result += reading("Solidified mass", mass(deposit.delivered.mass));
        result += reading("Fissure floor", mass(deposit.floorMass));
        result += reading("Fissure roof", mass(deposit.roofMass));
        result += reading("Gap volume", std::format("{:.6g} m³", deposit.gapVolumeCubicMeters));
        result += reading("Heat to ground", heat(deposit.conductedEnergy));
        result += reading("Radiated to space", heat(deposit.emittedEnergy));
    }
    return result;
}

} // namespace

void DiagnosticHud::publishLavaReadings(const PlanetSurfaceMap& map, std::optional<std::uint32_t> cell) {
    if (!cell) {
        displayedLavaCell_.reset();
        return;
    }
    if (displayedLavaCell_ == cell && displayedLavaInventory_.lock() == map.inventory &&
        displayedLavaFlow_.lock() == map.mantleFlow) {
        return;
    }
    if (!displayedLavaCell_ && planetInspectorPage() == 0) {
        if (auto* scroll = document_->GetElementById("surface-inspector-scroll")) {
            scroll->SetScrollTop(0.f);
        }
    }

    auto& document = *document_;
    const auto survey = render::world::readLavaMap(map);
    const auto text = [&](const char* identifier, const std::string& value) {
        setDocumentElementText(document, identifier, value.c_str());
    };
    const bool valid = survey && *cell < survey->columns.size();
    const bool occupied = valid && survey->peakMass > 0;
    publishMapRamp(document, engine::camera::OrbitalDiagnosticOverlayMode::Lava, 0., 1., occupied, false);
    text("surface-map-range", occupied ? "Cube root scale" : "");
    text("surface-map-minimum", occupied ? "No deposit" : "");
    text("surface-map-maximum", occupied ? "Peak " + mass(survey->peakMass) : "");
    text("lava-key", occupied ? "Rings mark the largest pulse per cell in the last interval" : "");
    if (valid) {
        const auto& column = survey->columns[*cell];
        text("surface-map-here", std::format("Cell {} · {}", *cell, mass(column.depositedMass)));
        text("lava-local",
             occupied ? std::format("{} · Last interval +{}", pulseCount(column.pulses), mass(column.intervalMass))
                      : "No lava deposits yet");
        text("probe-lava", lavaReading(map, *survey, *cell));
    } else {
        text("surface-map-here", "Lava survey unavailable");
        text("lava-local", "");
        text("probe-lava", "");
    }
    displayedLavaCell_ = cell;
    displayedLavaInventory_ = map.inventory;
    displayedLavaFlow_ = map.mantleFlow;
}

} // namespace derivean::application::ui
