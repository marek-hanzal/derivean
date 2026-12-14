#pragma once

#include "../ProfileRepresentation.hpp"
#include "RefinementReadout.hpp"
#include "RefinementTrial.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementView {
struct PeakExperiment {
    PartitionMeasurement localPartition;
    PartitionMeasurement uniformPartition;
    std::vector<std::array<double, 2>> changedFootprints;
    ReadoutComparison readouts;
};

[[nodiscard]] PeakExperiment measurePeak(const world::MatterView& source, const ProfileLinear& reference,
                                         double tolerance);
} // namespace derivean::engine::test::spatialAccuracy::refinementView
