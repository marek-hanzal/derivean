#pragma once
#include "planet-view/schema/NeighborhoodReading.hpp"
#include "planet-view/schema/Source.hpp"
#include <expected>
#include <string>

namespace derivean::engine::planetView {
[[nodiscard]] std::expected<std::vector<NeighborhoodReading>, std::string> readNeighborhoods(
    const Source& source, world::Vector3Double positionMeters, std::span<const double> halfWidthsMeters);
} // namespace derivean::engine::planetView
