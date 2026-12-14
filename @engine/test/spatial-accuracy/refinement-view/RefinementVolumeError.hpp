#pragma once

#include "../ProfileRepresentation.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::spatialAccuracy::refinementView {
inline constexpr double volumeDensityTolerance = 0.125;

[[nodiscard]] double volumeDensityError(const world::MatterView& source);
[[nodiscard]] double referenceVolumeDensityError(const world::MatterView& source, const ProfileLinear& reference,
                                                 double crossSectionSquareMeters);
} // namespace derivean::engine::test::spatialAccuracy::refinementView
