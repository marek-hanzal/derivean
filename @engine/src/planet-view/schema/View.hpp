#pragma once

#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "camera/schema/OrbitalOrientation.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/Selection.hpp"

#include <optional>

namespace derivean::engine::planetView {

using camera::VectorOverlayMode;

struct View {
    double longitudeRadians = 0.55;
    double latitudeRadians = 0.28;
    camera::OrbitalOrientation orbitalOrientation = camera::orbitalOrientationFromSpherical(0.55, 0.28);
    double zoom = 1.0;
    bool flatMap = false;
    double flatZoom = 1.0;
    double flatCenterLongitudeRadians = 0.0;
    double flatCenterLatitudeRadians = 0.0;
    bool showGrid = false;
    bool showContours = true;
    Layer layer = Layer::natural;
    VectorOverlayMode vectorOverlay = VectorOverlayMode::None;
    std::optional<Selection> selection{};
    bool daylight = true;

    bool operator==(const View&) const = default;
};

} // namespace derivean::engine::planetView
