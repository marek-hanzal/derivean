#pragma once
#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/Reading.hpp"
#include "planet-view/schema/Selection.hpp"
#include <string>

namespace derivean::application::ui {
[[nodiscard]] std::string layerVector(engine::planetView::Layer layer, const engine::planetView::Reading& reading);
[[nodiscard]] std::string motionReport(const engine::planetView::Reading& reading);
[[nodiscard]] std::string materialTravel(const engine::planetView::Selection& selection,
                                         const engine::planetView::Reading& reading);
} // namespace derivean::application::ui
