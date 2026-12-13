#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-map-inspector/fn/SelectMagmaPath.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <cmath>
#include <cstdint>
#include <format>
#include <optional>
#include <string>

namespace derivean::application::ui {
namespace magmaSection {

inline std::string meters(double value) {
    // Keep the unit on the same line even for subpixel rises in scientific notation.
    return value == 0. ? "0 m" : std::format("{:.{}g} m", value, std::abs(value) < 1. ? 4 : 8);
}

inline std::string readings(const simulation::planet::MagmaPath& path) {
    const double extentMeters = path.outletHeightMeters - path.sourceHeightMeters;
    const double directionLengthSquared = world::computeVectorLengthSquared(path.direction);
    const auto extracted = path.transfer.extracted.mass;
    const auto delivered = path.transfer.delivered.mass;
    if (!(extentMeters > 0.) || !std::isfinite(extentMeters) || !(directionLengthSquared > 0.) ||
        !std::isfinite(directionLengthSquared) || delivered < 0 || extracted < delivered ||
        (extracted > 0 && !(path.riseMeters >= 0. && path.riseMeters <= extentMeters))) {
        return "Magma section unavailable";
    }

    const auto position = simulation::sphere::computeGeographicCoordinatesDegrees(path.direction);
    std::string trace;
    std::string rise;
    std::string result = "<span>No transfer</span>";
    if (extracted > 0) {
        // Only the vertical scale is physical. An open fracture alone draws no connecting stroke.
        trace = std::format(R"(<div class="magma-rise" style="height: {:.8f}%;"><div class="magma-front"></div></div>)",
                            100. * (path.riseMeters / extentMeters));
        rise = "Rise " + meters(path.riseMeters);
        result = delivered > 0 ? "<span>Reached outlet</span>"
                               : std::format("<span>Stopped</span><span>{}</span>",
                                             meters(-path.sourceHeightMeters - path.riseMeters));
    }

    return std::format(
        R"(<div class="magma-profile {}">)"
        R"(<div class="magma-heading"><span>Depth from reference</span>)"
        R"(<span>Last interval</span><span>Marker {}</span></div>)"
        R"(<div class="magma-body"><div class="magma-depths">)"
        R"(<div class="magma-reading"><span>Outlet</span><span>{}</span></div>)"
        R"(<div class="magma-reading magma-result">{}</div>)"
        R"(<div class="magma-reading"><span>Source</span><span>{}</span></div></div>)"
        R"(<div class="magma-scale"><div class="magma-midpoint"></div>{}</div>)"
        R"(<div class="magma-position">)"
        R"(<div>{:.8f}° {}</div><div>{:.8f}° {}</div><div class="magma-result">{}</div></div></div></div>)",
        delivered > 0   ? "magma-arrival"
        : extracted > 0 ? "magma-retained"
                        : "magma-idle",
        path.markerIndex, meters(-path.outletHeightMeters), result, meters(-path.sourceHeightMeters), trace,
        std::abs(position.latitudeDegrees), position.latitudeDegrees < 0. ? "S" : "N",
        std::abs(position.longitudeDegrees), position.longitudeDegrees < 0. ? "W" : "E", rise);
}

} // namespace magmaSection

inline void publishMagmaSection(Rml::ElementDocument& document, const render::world::PlanetSurfaceMap& map,
                                std::optional<std::uint32_t> cellIndex) {
    auto* section = document.GetElementById("magma-section");
    if (!section) {
        return;
    }
    if (auto* header = document.GetElementById("surface-hud")) {
        header->SetClass("has-magma-section", cellIndex.has_value());
    }
    if (!cellIndex) {
        section->SetProperty("display", "none");
        section->SetInnerRML("");
        return;
    }

    // Share the legend stack so a wrapped legend or a landing banner moves the section with it.
    if (auto* scale = document.GetElementById("surface-map-scale");
        scale && section->GetParentNode() != scale->GetParentNode()) {
        scale->GetParentNode()->InsertBefore(section->GetParentNode()->RemoveChild(section), scale);
    }
    const auto* path = map.mantleFlow ? selectMagmaPath(map.mantleFlow->magmaPaths, *cellIndex) : nullptr;
    section->SetProperty("display", "block");
    section->SetInnerRML(path             ? magmaSection::readings(*path)
                         : map.mantleFlow ? "No magma path in this cell last interval"
                                          : "Magma section unavailable");
}

} // namespace derivean::application::ui
