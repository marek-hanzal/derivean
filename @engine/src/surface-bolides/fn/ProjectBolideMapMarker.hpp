#pragma once

#include "planet-view/schema/View.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <optional>

namespace derivean::engine::surfaceBolides {

struct ProjectedBolideMapMarker {
    double screenHorizontalPixels = 0.0;
    double screenVerticalPixels = 0.0;
    double normalizedHorizontal = 0.0;
    double normalizedVertical = 0.0;
};

// Projects an incoming bolide arrival location onto either the 2:1 flat map or the front hemisphere of the
// orbital 3D globe using the exact same camera projection as PlanetPointOfInterest.
[[nodiscard]] std::optional<ProjectedBolideMapMarker> projectBolideMapMarker(
    const core::Vector3Double& unitDirection, double latitudeDegrees, double longitudeDegrees,
    const planetView::View& view, double viewportWidthPixels, double viewportHeightPixels) noexcept;

} // namespace derivean::engine::surfaceBolides
