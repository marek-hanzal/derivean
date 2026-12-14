#pragma once

#include "../ProfileRepresentation.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::spatialAccuracy::refinementControl {
inline constexpr double volumeDensityTolerance = 0.125;

[[nodiscard]] double volumeDensityError(const world::MatterView& source);
[[nodiscard]] double referenceVolumeDensityError(const world::MatterView& source, const ProfileLinear& reference,
                                                 world::SpaceBox body);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
