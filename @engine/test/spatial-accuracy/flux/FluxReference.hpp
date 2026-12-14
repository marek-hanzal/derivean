#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::engine::test::spatialAccuracy::flux {
// Values are integrated areas times signed effective seconds for the three fine faces.
inline constexpr std::array wholeWeightsSquareMeterSeconds{8.0, 16.0, 8.0};
inline constexpr std::array reverseWeightsSquareMeterSeconds{-8.0, -16.0, -8.0};
inline constexpr std::array gapWeightsSquareMeterSeconds{0.0, 0.0, 0.0};

void checkFluxState(const world::MatterView& before, const world::MatterView& after,
                    const std::array<double, 3>& weightsSquareMeterSeconds,
                    world::Vector3Double translationMeters = {});
void requireSameFluxMatter(const world::MatterView& first, const world::MatterView& second);
} // namespace derivean::engine::test::spatialAccuracy::flux
