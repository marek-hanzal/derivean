#pragma once
#include "spatial-dependency/schema/SpatialChange.hpp"
#include "spatial-dependency/schema/SpatialRead.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::refinement {
[[nodiscard]] std::expected<std::vector<std::size_t>, std::string> invalidatedReaders(
    std::span<const SpatialRead> reads, std::span<const SpatialChange> changes);
} // namespace derivean::simulation::refinement
