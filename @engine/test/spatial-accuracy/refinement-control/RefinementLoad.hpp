#pragma once

#include "RefinementTrial.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
struct LoadExperiment {
    double localPeakNewtons;
    double thresholdNewtons;
    PartitionMeasurement idle;
    PartitionMeasurement loaded;
    PartitionMeasurement released;
    std::vector<std::array<double, 2>> loadedFootprints;
};

[[nodiscard]] LoadExperiment measureLoad(const world::MatterView& source);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
