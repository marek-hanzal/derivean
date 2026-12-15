#pragma once

#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/Selection.hpp"

#include <optional>

namespace derivean::engine::planetView {

struct View {
    double longitudeRadians = 0.55;
    double latitudeRadians = 0.28;
    double zoom = 1.0;
    bool flatMap = false;
    double flatZoom = 0.92;
    double flatCenterLongitudeRadians = 0.0;
    double flatCenterLatitudeRadians = 0.0;
    bool showGrid = false;
    Layer layer = Layer::natural;
    std::optional<Selection> selection{};
    bool daylight = true;

    bool operator==(const View&) const = default;
};

} // namespace derivean::engine::planetView
