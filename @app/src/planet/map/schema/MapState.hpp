#pragma once
#include "camera/schema/FlightState.hpp"
#include "planet-view/schema/View.hpp"
#include "planet/map/schema/MapCamera.hpp"
#include <variant>

namespace derivean::application {
// The inactive view is the map while exploring, and the previous globe or cut while the map is open.
struct MapState {
    using Camera = std::variant<MapCamera, engine::camera::FlightState>;
    std::optional<engine::planetView::Ray> observer;
    // Returning and reopening can both occur before the next submission. A run or local visit reset clears both.
    std::optional<Camera> returningCamera;
    std::optional<engine::planetView::View> inactiveView;
    bool inactiveInspectorVisible = false;
};
} // namespace derivean::application
