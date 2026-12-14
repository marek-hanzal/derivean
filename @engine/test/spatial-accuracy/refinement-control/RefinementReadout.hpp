#pragma once

#include "../ProfileRepresentation.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
struct DensityCell {
    double lowerMeters;
    double upperMeters;
    double minimumDensity;
    double maximumDensity;
    double density;
    double errorBound;
    std::size_t depth;
};

struct DensityReadout {
    std::vector<DensityCell> cells;
    double maximumErrorBound = 0;
    double maximumReferenceError = 0;
    double milliseconds = 0;
    std::size_t queries = 0;
};

struct ReadoutComparison {
    DensityReadout local;
    DensityReadout uniform;
};

[[nodiscard]] ReadoutComparison compareReadouts(const world::MatterView& source, const ProfileLinear& reference,
                                                double tolerance);
void verifyPreservedReadout(const world::MatterView& partition, const DensityReadout& original);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
