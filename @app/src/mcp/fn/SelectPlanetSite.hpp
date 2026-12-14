#pragma once
#include "planet-view/fn/PlanetView.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application::detail {
[[nodiscard]] inline std::expected<engine::planetView::Selection, std::string> selectPlanetSite(
    const nlohmann::json& arguments, const engine::planetView::Source& source, const engine::planetView::View& view,
    double aspectRatio) {
    if (arguments.contains("positionMeters")) {
        const auto& position = arguments.at("positionMeters");
        return engine::planetView::Selection{{position.at(0), position.at(1), position.at(2)}};
    }
    if (arguments.contains("screen")) {
        const auto& screen = arguments.at("screen");
        return engine::planetView::pick(source, view, aspectRatio, screen.at(0), screen.at(1));
    }
    if (!view.selection) {
        return std::unexpected("Select a site using positionMeters or screen.");
    }
    return *view.selection;
}
} // namespace derivean::application::detail
