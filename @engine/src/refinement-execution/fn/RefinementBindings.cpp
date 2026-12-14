#include "refinement-execution/schema/RefinementBindings.hpp"

#include "calculation-execution/schema/Activation.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/Occurrence.hpp"
#include "interval/fn/Intervals.hpp"
#include "refinement-execution/fn/RetainedMatterBytes.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "refinement-graph/schema/RefinementParameters.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::refinement {
std::expected<physical::IntervalInput, std::string> RefinementBindings::readInterval(
    const execution::Occurrence& occurrence) const {
    const auto physicalInterval = simulation::time::physicalInterval(parameters->physical, occurrence.interval);
    if (!physicalInterval) {
        return std::unexpected("cannot map the refinement occurrence to physical time");
    }
    return physical::IntervalInput{{occurrence.area, occurrence.interval, *physicalInterval, 0}};
}

std::expected<void, std::string> RefinementBindings::validateFrame(
    const simulation::time::PhysicalInterval& physicalInterval, const std::vector<execution::Activation>& roots) const {
    if (!parameters || physicalInterval != parameters->physical || roots.size() != 1 || roots.front().sleeping ||
        roots.front().interval != parameters->root || !roots.front().subgraph.empty()) {
        return std::unexpected("local refinement requires one full coupled graph activation and the prepared clock");
    }
    return {};
}

std::expected<void, std::string> RefinementBindings::validateBase(const world::MatterView& base) const {
    const auto root = simulation::interval::intervalBounds(parameters->root);
    if (!root || root->parent) {
        return std::unexpected("local refinement sample requires a full root interval");
    }
    if (!base || !base->fields || base->fields->revision == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("local refinement sample requires a valid matter view and a successor revision");
    }
    if (base->fields->extents.size() > limits.matter.maximumResultPoints) {
        return std::unexpected("base matter exceeds the sample refinement point limit");
    }
    if (retainedMatterBytes({base.get()}) > limits.budget.stateBytes) {
        return std::unexpected("base matter exceeds the sample refinement state limit");
    }
    return {};
}

bool RefinementBindings::recordFootprint(std::uint64_t materialBytes, execution::ExecutionCounts& counts) const {
    const auto bytes = materialBytes + deferralBytes;
    counts.peakCandidateBytes = std::max(counts.peakCandidateBytes, bytes);
    return bytes <= limits.budget.stateBytes;
}

void RefinementBindings::setPendingIntervals(std::size_t pendingIntervals) {
    if (parameters->pendingIntervals != pendingIntervals) {
        auto updated = *parameters;
        updated.pendingIntervals = pendingIntervals;
        parameters = std::make_shared<const physical::RefinementParameters>(std::move(updated));
    }
}

std::uint64_t RefinementBindings::evaluationsRemaining(const execution::ExecutionCounts& counts) const {
    return limits.maximumEvaluations - counts.evaluations;
}
} // namespace derivean::engine::refinement
