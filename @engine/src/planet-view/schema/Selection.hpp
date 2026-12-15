#pragma once
#include "planet-view/schema/MaterialObservation.hpp"
#include "planet-view/schema/Ray.hpp"
#include "planet-view/schema/VacantOrigin.hpp"
#include <optional>

namespace derivean::engine::planetView {
struct Selection {
    world::Vector3Double positionMeters;
    // Keep the ray for rechecking which side owns a rounded surface position. Always resolve ownership anew.
    std::optional<Ray> surfaceRay{};
    world::Vector3Double centerDirection{0, 0, 1};
    // A cut pick retains its initial XYZ. With a surface ray the anchor is the boundary for absolute depth.
    std::optional<world::Vector3Double> anchorMeters{};
    // Independent of the fixed-site query. Starting or restoring a run discards this observation.
    std::optional<MaterialObservation> materialOrigin{};
    // A selected gap stays untracked even when matter later enters it. A new pick starts a new selection.
    std::optional<VacantOrigin> vacantOrigin{};
};
} // namespace derivean::engine::planetView
