#include "ui/service/DiagnosticHud.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "magma-map/fn/MagmaAppearance.hpp"
#include "magma-section/fn/PublishMagmaSection.hpp"
#include "planet-map-inspector/fn/FormatMaterialReading.hpp"
#include "planet-map-inspector/fn/PublishMaterialLegend.hpp"
#include "planet-map-inspector/fn/SelectMagmaPath.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <format>
#include <string>
#include <string_view>

namespace derivean::application::ui {
namespace {

using simulation::planet::MagmaPath;

void publishMagmaKey(Rml::ElementDocument& document, const simulation::planet::MantleFlow& flow) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto swatch = [&](const char* identifier, glm::vec3 color) {
        if (auto* element = document.GetElementById(identifier)) {
            element->SetProperty("background-color", mapColorCode(color));
        }
    };
    swatch("magma-key-inactive", render::world::inactiveMagmaColor);
    swatch("magma-key-intrusion", render::world::intrudedMagmaColor);
    swatch("magma-key-low", render::world::surfaceMapColor(0., Mode::Magma));
    swatch("magma-key-high", render::world::surfaceMapColor(1., Mode::Magma));
    const auto peak = render::world::maximumDeliveredMagmaKilograms(flow);
    const auto scale = peak > 0. ? std::format("Square root scale · Peak {:.5g} kg · Rings mark transfer sites", peak)
                                 : "No surface delivery this interval";
    setDocumentElementText(document, "magma-scale", scale.c_str());
}

const char* pathStatus(const MagmaPath& path) {
    const auto& transfer = path.transfer;
    if (transfer.delivered.mass > 0) {
        return transfer.delivered.mass == transfer.extracted.mass ? "Reached surface" : "Partial delivery";
    }
    return transfer.extracted.mass > 0 ? "Intrusion" : "No transfer";
}

std::string pathBalance(const world::MagmaBudget& transfer) {
    const auto row = [](std::string_view label, const world::MaterialBalance& amount) {
        return std::format(R"(<div class="profile-row"><span class="profile-location">{}</span>)"
                           R"(<span>{:.6g}</span><span>{:.6g}</span></div>)",
                           label, world::massKilograms(amount), world::internalEnergyJoules(amount));
    };
    // Report the selected path only. The energy left in the host includes heat lost to the walls.
    const world::MaterialBalance source{transfer.extracted.mass, transfer.extracted.internalEnergy};
    const world::MaterialBalance surface{transfer.delivered.mass, transfer.delivered.internalEnergy};
    auto retained = source;
    if (surface.mass < 0 || !world::postChange(retained, surface, true) || retained.mass < 0) {
        return R"(<div class="metric-warm">Invalid path balance</div>)";
    }
    return R"(<div class="profile-row profile-units"><span class="profile-location">Last interval</span>)"
           R"(<span>Mass · kg</span><span>Energy · J</span></div>)" +
           row("From source", source) + row("Left in rock", retained) + row("To surface", surface);
}

std::string pathReading(const MagmaPath& path) {
    const auto location = simulation::sphere::computeGeographicCoordinatesDegrees(path.direction);
    std::string result =
        std::format(R"(<div class="panel-heading">Magma · Marker #{} · {}</div>)", path.markerIndex, pathStatus(path));
    result += pathBalance(path.transfer);
    const auto metric = [&](std::string_view label, const std::string& value) {
        result += std::format(R"(<div class="metric-row"><span class="metric-label">{}</span>)"
                              R"(<span class="metric-value">{}</span></div>)",
                              label, value);
    };
    metric("Path latitude", std::format("{:+.7f}°", location.latitudeDegrees));
    metric("Path longitude", std::format("{:+.7f}°", location.longitudeDegrees));
    metric("Source height from R", formatSurfaceHeight(path.sourceHeightMeters));
    metric("Outlet height from R", formatSurfaceHeight(path.outletHeightMeters));
    metric("Rise from source", std::format("{:.7g} m", path.riseMeters));
    if (path.transfer.extracted.mass > 0 && path.transfer.delivered.mass == 0) {
        metric("Stop height from R", formatSurfaceHeight(path.sourceHeightMeters + path.riseMeters));
    }
    metric("Feeder width", std::format("{:.5g} m", path.feederWidthMeters));
    metric("Mouth width", std::format("{:.5g} m", path.mouthWidthMeters));
    metric("Source / host", std::format("{} / {}", formatTemperature(path.sourceTemperatureKelvin),
                                        formatTemperature(path.hostTemperatureKelvin)));
    metric("Pressure head", std::format("{:.5g} Pa", path.pressureHeadPascals));
    metric("Ascent speed", std::format("{:.5g} m/s", path.velocityMetersPerSecond));
    metric("Travel time", std::format("{:.5g} s", path.travelSeconds));
    return result;
}

} // namespace

void DiagnosticHud::publishMagmaReadings(const render::world::PlanetSurfaceMap& map,
                                         std::optional<std::uint32_t> cell) {
    const bool newInterval = cell && displayedMagmaFlow_.lock() != map.mantleFlow;
    if (cell == displayedMagmaCell_ && !newInterval) {
        return;
    }
    publishMagmaSection(*document_, map, cell);
    if (!cell) {
        displayedMagmaCell_.reset();
        displayedMagmaFlow_.reset();
        return;
    }

    if (!displayedMagmaCell_ && planetInspectorPage() == 0) {
        if (auto* scroll = document_->GetElementById("surface-inspector-scroll")) {
            scroll->SetScrollTop(0.f);
        }
    }
    const auto& flow = *map.mantleFlow;
    if (newInterval) {
        publishMagmaKey(*document_, flow);
    }
    const auto* path = selectMagmaPath(flow.magmaPaths, *cell);
    const auto text = [this](const char* identifier, const std::string& value) {
        setDocumentElementText(*document_, identifier, value.c_str());
    };
    text("surface-map-range", std::format("{:.6g} s", flow.durationSeconds));
    text("surface-map-minimum", std::format("Cell {}", *cell));
    text("surface-map-here", path ? pathStatus(*path) : "No path in this cell");
    text("surface-map-maximum", path ? std::format("Marker #{}", path->markerIndex) : "");
    text("probe-magma", path ? pathReading(*path) : R"(<div class="metric-label">No magma path in this cell</div>)");
    displayedMagmaFlow_ = map.mantleFlow;
    displayedMagmaCell_ = cell;
}

} // namespace derivean::application::ui
