#pragma once

#include "../ProfileRepresentation.hpp"
#include "RefinementTrial.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
struct PeakPartition {
    PartitionMeasurement measurement;
    world::MatterView matter;
    double densityError;
};

struct PeakMeasurement {
    PeakPartition local;
    PeakPartition uniform;
    double originalDensityError;
    double totalMassKilograms;
    std::vector<std::array<double, 2>> changedFootprints;
};

[[nodiscard]] PeakMeasurement measurePeak(const world::MatterView& source, const ProfileLinear& reference);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
