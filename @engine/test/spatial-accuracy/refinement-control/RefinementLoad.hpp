#pragma once

#include "RefinementTrial.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
struct LoadMeasurement {
    double localPeakNewtons;
    double thresholdNewtons;
    PartitionMeasurement idle;
    PartitionMeasurement loaded;
    PartitionMeasurement released;
    std::vector<std::array<double, 2>> loadedFootprints;
};

[[nodiscard]] LoadMeasurement measureLoad(const world::MatterView& source);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
