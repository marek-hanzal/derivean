#pragma once
#include "planet-view/schema/View.hpp"

namespace derivean::application {
// The inactive view is the map while exploring, and the previous globe or cut while the map is open.
struct MapState {
    std::optional<engine::planetView::Ray> observer;
    std::optional<engine::planetView::View> inactiveView;
    bool inactiveInspectorVisible = false;
};
} // namespace derivean::application
