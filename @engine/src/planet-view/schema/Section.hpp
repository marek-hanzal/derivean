#pragma once
#include "planet-view/schema/SectionRotation.hpp"
#include <optional>

namespace derivean::engine::planetView {
struct Section {
    world::Vector3Double right;
    world::Vector3Double up;
    double angleRadians;
    double zoom = 1;
    std::optional<SectionRotation> rotation{};
};
} // namespace derivean::engine::planetView
