#pragma once
#include "terrain-detail/schema/Coverage.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::engine::terrainDetail {
// Only pass a previously completed build. No source or region is mutated, including on cancellation.
[[nodiscard]] std::expected<Coverage, std::string> buildCoverage(const voxelStream::Source& source,
                                                                 const Coverage* previous = nullptr,
                                                                 std::stop_token cancellation = {});
} // namespace derivean::engine::terrainDetail
