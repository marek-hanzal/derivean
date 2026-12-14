#pragma once

#include "../ProfileRepresentation.hpp"
#include "RefinementTrial.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementView {
struct PeakPartition {
    PartitionMeasurement measurement;
    world::MatterView matter;
    double densityError;
};

struct PeakExperiment {
    PeakPartition local;
    PeakPartition uniform;
    double originalDensityError;
    double totalMassKilograms;
    world::Vector3Double bodyDimensionsMeters;
    std::vector<std::array<double, 2>> changedFootprints;
};

[[nodiscard]] PeakExperiment measurePeak(const world::MatterView& source, const ProfileLinear& reference);
} // namespace derivean::engine::test::spatialAccuracy::refinementView
