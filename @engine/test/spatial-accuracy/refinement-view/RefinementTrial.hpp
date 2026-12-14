#pragma once

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/service/SampleStore.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "refinement-graph/schema/RefinementInputs.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <variant>

namespace derivean::engine::test::spatialAccuracy::refinementView {
using DisplayStore = execution::SampleStore<simulation::time::SampleTime, std::monostate>;

struct PartitionMeasurement {
    std::size_t beforePoints;
    std::size_t afterPoints;
    std::size_t retainedBytes;
    execution::ExecutionCounts counts;
    double milliseconds;
    std::uint64_t relativeSecond;
    std::uint64_t beforeRevision;
    std::uint64_t afterRevision;
};

[[nodiscard]] DisplayStore beginDisplayTrial(const world::MatterView& source);
[[nodiscard]] PartitionMeasurement advanceDisplayTrial(DisplayStore& store,
                                                       simulation::refinement::RefinementRequestLaw request);
[[nodiscard]] simulation::refinement::RefinementCandidate makeDisplayCandidate(
    const simulation::graph::CalculationContext& context, world::SpaceBox region, world::SpaceBox reads,
    std::string_view observable, std::string_view unit, double tolerance, double error,
    simulation::refinement::ActivitySource source);
} // namespace derivean::engine::test::spatialAccuracy::refinementView
