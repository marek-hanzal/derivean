#pragma once

#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <optional>

namespace derivean::engine::test::spatialAccuracy::adaptive {
inline constexpr double maximumOwnerCubicMeters = 0.125;

[[nodiscard]] simulation::refinement::ActivityAssessment laneActivity(
    const world::MatterView& matter, world::SpaceBox region,
    std::optional<simulation::refinement::ActivitySource> imposedSignal, bool known = true);
[[nodiscard]] std::size_t countLaneOwners(const world::MatterView& matter, world::SpaceBox region);
[[nodiscard]] double largestLaneOwnerCubicMeters(const world::MatterView& matter, world::SpaceBox region);
} // namespace derivean::engine::test::spatialAccuracy::adaptive
