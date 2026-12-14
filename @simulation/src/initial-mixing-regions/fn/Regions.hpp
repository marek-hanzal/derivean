#pragma once
#include "initial-mixing-regions/schema/Settings.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include <array>
#include <expected>
#include <string>

namespace derivean::simulation::initialMixing {
using Centers = std::array<world::Vector3Double, 64>;

[[nodiscard]] std::expected<Centers, std::string> chooseCenters(std::uint64_t seed, double outerRadiusMeters);
[[nodiscard]] double regionWeight(const Centers& centers, double squaredLength, const world::MaterialVolume& extent);
} // namespace derivean::simulation::initialMixing
