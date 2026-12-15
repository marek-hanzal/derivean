#pragma once
#include "planet-view/schema/View.hpp"
#include "planet/map/schema/MapCamera.hpp"
#include <memory>
#include <variant>

namespace derivean::application {
struct LocalTerrainFrame;

// The inactive view is the map while exploring, and the previous globe or cut while the map is open.
struct MapState {
    using Camera = std::variant<MapCamera, std::shared_ptr<const LocalTerrainFrame>>;
    std::optional<engine::planetView::Ray> observer;
    // Returning and reopening can both occur before the next submission. A run or local visit reset clears both.
    std::optional<Camera> returningCamera;
    std::optional<engine::planetView::View> inactiveView;
    bool inactiveInspectorVisible = false;
};
} // namespace derivean::application
