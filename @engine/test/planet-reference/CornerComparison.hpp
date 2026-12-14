#pragma once
#include "Study.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::engine::test::planetReference {
struct CornerComparison {
    std::vector<std::vector<Vector3Double>> unmixed;
    std::vector<Vector3Double> originalAccelerations;
    std::vector<Vector3Double> mixedAccelerations;
};

void compareCorners(CornerComparison& comparison, const world::MatterView& initial, const world::MatterView& current,
                    double amplitude, std::size_t step);
} // namespace derivean::engine::test::planetReference
