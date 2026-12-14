#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::refinement {
using RefinementOwners = std::shared_ptr<const std::vector<std::uint32_t>>;
using RefinementSupportKey = std::array<double, 6>;

struct RefinementOwnerSearch {
    const world::MatterView& matter;
    std::span<const RefinementCandidate> candidates;
    std::span<const std::optional<interval::IntervalPosition>> futureStarts;
    std::span<RefinementOwners> owners;
    std::map<RefinementSupportKey, RefinementOwners> inspected{};
};
} // namespace derivean::simulation::refinement
