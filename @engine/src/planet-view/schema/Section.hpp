#pragma once
#include "matter-section/schema/SectionCoordinate.hpp"
#include "planet-view/schema/SectionRotation.hpp"
#include <optional>

namespace derivean::engine::planetView {
struct Section {
    world::Vector3Double right;
    world::Vector3Double up;
    double angleRadians;
    double zoom = 1;
    std::optional<SectionRotation> rotation{};
    // Image center relative to the center of mass, measured along right and up.
    world::SectionCoordinate offsetMeters{};
};
} // namespace derivean::engine::planetView
