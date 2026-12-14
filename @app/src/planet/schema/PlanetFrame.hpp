#pragma once
#include "planet-run/service/PlanetRun.hpp"
#include "planet-view/fn/PlanetView.hpp"

namespace derivean::application {
// The snapshot owns every physical input for this image, including its exact sample time.
struct PlanetFrame {
    engine::planetRun::Status status;
    engine::planetView::View view;
    std::optional<engine::planetView::Projection> projection;
    std::optional<engine::planetView::Reading> selection;
    double aspectRatio = 1.6;
    bool inspectorVisible = false;
};
} // namespace derivean::application
