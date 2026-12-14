#pragma once
#include "matter-refinement/schema/MatterPartitionChange.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetRun {
[[nodiscard]] std::expected<void, std::string> extendPlanetLayers(std::vector<std::size_t>& layers,
                                                                  std::span<const world::MatterPartitionChange> changes,
                                                                  std::size_t count);
} // namespace derivean::engine::planetRun
