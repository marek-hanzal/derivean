#pragma once
#include "matter-sphere/schema/MatterSphereReading.hpp"
#include "planet-view/schema/Source.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetView {
// Inspect the closed ball at the reported planet XYZ using the same retained source as the point read.
[[nodiscard]] std::expected<world::MatterSphereReading, std::string> inspectMatterSphere(
    const Source& source, world::Vector3Double centerMeters, double radiusMeters);
} // namespace derivean::engine::planetView
