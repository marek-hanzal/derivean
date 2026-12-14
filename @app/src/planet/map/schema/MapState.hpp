#pragma once
#include "planet-view/schema/View.hpp"

namespace derivean::application {
// The inactive view is the map while exploring, and the previous globe or cut while the map is open.
struct MapState {
    std::optional<engine::planetView::Ray> observer;
    // Returning and reopening can both occur before the next submission. A run or local visit reset clears both.
    std::optional<engine::planetView::Ray> returningObserver;
    std::optional<engine::planetView::View> inactiveView;
    bool inactiveInspectorVisible = false;
};
} // namespace derivean::application
