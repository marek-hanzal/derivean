#pragma once
#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/Section.hpp"
#include "planet-view/schema/Selection.hpp"

namespace derivean::engine::planetView {
struct View {
    // At rest look from (-3, -4, 0) as in the S08 comparison.
    double longitudeRadians = -2.214297435588181;
    double latitudeRadians = 0;
    double zoom = 1;
    Layer layer = Layer::iron;
    std::optional<Section> section{};
    std::optional<Selection> selection{};
    bool daylight = false;
};
} // namespace derivean::engine::planetView
