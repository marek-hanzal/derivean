#pragma once

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-execution/schema/RefinementLimits.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <variant>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
using ControlStore = execution::SampleStore<simulation::time::SampleTime, std::monostate>;

struct PartitionMeasurement {
    std::size_t beforePoints;
    std::size_t afterPoints;
    std::size_t retainedBytes;
    execution::ExecutionCounts counts;
    double milliseconds;
    std::uint64_t relativeSecond;
};

[[nodiscard]] ControlStore beginControlTrial(const world::MatterView& source);
[[nodiscard]] PartitionMeasurement advanceControlTrial(ControlStore& store,
                                                       simulation::refinement::RefinementRequestLaw request,
                                                       refinement::RefinementLimits limits = {});
[[nodiscard]] simulation::refinement::RefinementCandidate makeControlCandidate(
    const simulation::graph::CalculationContext& context, world::SpaceBox region, world::SpaceBox reads,
    std::string_view observable, std::string_view unit, double tolerance, double error,
    simulation::refinement::ActivitySource source);
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
