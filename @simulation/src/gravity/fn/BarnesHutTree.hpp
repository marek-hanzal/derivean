#pragma once
#include "gravity/schema/GravityField.hpp"
#include "gravity/schema/GravitySample.hpp"
#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <string>

namespace derivean::simulation::gravity {
[[nodiscard]] std::expected<BarnesHutTree, std::string> buildBarnesHutTree(
    std::span<const world::Vector3Double> centroidsMeters, std::span<const double> massesKilograms,
    std::span<const double> equivalentRadiiMeters);

[[nodiscard]] std::expected<GravitySample, std::string> evaluateTreeSample(const GravityField& field,
                                                                           world::Vector3Double targetPositionMeters,
                                                                           double targetSofteningRadiusMeters,
                                                                           std::optional<std::size_t> excludedPoint);
} // namespace derivean::simulation::gravity
