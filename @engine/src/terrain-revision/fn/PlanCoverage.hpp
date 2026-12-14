#pragma once
#include "terrain-detail/schema/Coverage.hpp"
#include "terrain-revision/schema/CoveragePlan.hpp"
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::engine::terrainDetail {
[[nodiscard]] std::expected<CoveragePlan, std::string> planCoverage(const world::MatterSnapshot& next,
                                                                    const Coverage* previous,
                                                                    std::stop_token cancellation);
} // namespace derivean::engine::terrainDetail
