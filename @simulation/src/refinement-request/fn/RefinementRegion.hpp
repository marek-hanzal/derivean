#pragma once
#include "refinement-request/schema/RefinementRegion.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::refinement {
[[nodiscard]] bool validRefinementRegion(const RefinementRegion& region);
[[nodiscard]] std::expected<RefinementRegion, std::string> makeRefinementRegion(world::Vector3Double centerMeters,
                                                                                double accuracyReachMeters,
                                                                                double readReachMeters);
} // namespace derivean::simulation::refinement
