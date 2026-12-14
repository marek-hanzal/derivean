#pragma once

#include "RefinementTrial.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::engine::test::spatialAccuracy::refinementView {
struct PrescribedLoad {
    world::Vector3Double positionMeters;
    world::Vector3Double forceNewtons;
};

struct LoadExperiment {
    std::array<PrescribedLoad, 2> loads;
    world::Vector3Double resultantNewtons;
    world::Vector3Double momentNewtonMeters;
    double localPeakNewtons;
    double thresholdNewtons;
    simulation::refinement::ActivityAssessment assessment;
    PartitionMeasurement idle;
    PartitionMeasurement loaded;
    PartitionMeasurement released;
};

[[nodiscard]] LoadExperiment measureLoad(const world::MatterView& source);
} // namespace derivean::engine::test::spatialAccuracy::refinementView
