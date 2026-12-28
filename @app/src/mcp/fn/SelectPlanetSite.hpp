#pragma once

#include "planet-view/fn/PlanetView.hpp"
#include "planet/service/PlanetControl.hpp"

#include <expected>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application::detail {

[[nodiscard]] inline std::expected<core::Vector3Double, std::string> parseVector3(const nlohmann::json& array) {
    return core::Vector3Double{array.at(0).get<double>(), array.at(1).get<double>(), array.at(2).get<double>()};
}

[[nodiscard]] inline std::expected<engine::planetView::Selection, std::string> selectSite(
    const PlanetControl& planet, const engine::planetRun::Snapshot& snapshot, const engine::planetView::View& view,
    const nlohmann::json& arguments, const engine::surfaceExplorer::SurfaceRelief* liveSurfaceRelief = nullptr) {
    if (arguments.contains("positionMeters") && arguments.contains("screen")) {
        return std::unexpected("Supply either positionMeters or screen, not both.");
    }
    if (arguments.contains("positionMeters")) {
        auto position = parseVector3(arguments.at("positionMeters"));
        return engine::planetView::selectAtPosition(snapshot, *position, true, liveSurfaceRelief);
    }
    if (arguments.contains("screen")) {
        const auto& screen = arguments.at("screen");
        const auto* frame = planet.presented();
        const double aspect = frame ? frame->aspectRatio : 1.6;
        return engine::planetView::pickScreen(snapshot, view, aspect, screen.at(0).get<double>(),
                                              screen.at(1).get<double>());
    }
    if (view.selection) {
        return *view.selection;
    }
    return std::unexpected("Specify positionMeters or screen, or select a site first.");
}

} // namespace derivean::application::detail
