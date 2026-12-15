#pragma once
#include "spatial-index/schema/MatterSnapshot.hpp"
#include "terrain-detail/schema/Triangle.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::engine::terrainDetail {
[[nodiscard]] std::expected<std::vector<Triangle>, std::string> exterior(const world::MatterSnapshot& matter,
                                                                         const std::vector<bool>& changed,
                                                                         std::stop_token cancellation);
} // namespace derivean::engine::terrainDetail
