#include "refinement-execution/schema/RefinementBindings.hpp"

#include "refinement-execution/fn/RetainedMatterBytes.hpp"

#include "calculation-execution/fn/PlannedCalls.hpp"
#include "calculation-execution/fn/RouteChanges.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-graph/fn/Connect.hpp"
#include "interval/fn/Intervals.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-refinement/schema/MatterRefinement.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "refinement-graph/schema/RefinementPlan.hpp"
#include "spatial-dependency/fn/InvalidatedReaders.hpp"
#include "spatial-dependency/schema/SpatialChange.hpp"
#include "spatial-dependency/schema/SpatialRead.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::refinement {
namespace {
std::expected<std::size_t, std::string> affectedReaders(const physical::RefinementPlan& plan,
                                                        const physical::RefinementFluxBatch* flux,
                                                        const world::MatterRefinement& material) {
    std::vector<physical::SpatialRead> reads;
    const auto appendReader = [&](std::size_t index) {
        const auto& request = plan.candidates[index].request;
        reads.push_back({reads.size(), request.tolerance.observable, request.region.reads});
    };
    std::ranges::for_each(plan.selection.selected, appendReader);
    std::ranges::for_each(plan.selection.deferred, appendReader);
    if (flux) {
        for (auto read : flux->reads) {
            read.reader = reads.size();
            reads.push_back(std::move(read));
        }
    }
    std::vector<physical::SpatialChange> changes;
    changes.reserve(material.changes.size());
    for (const auto& change : material.changes) {
        changes.push_back({{}, change.region});
    }
    const auto invalidated = physical::invalidatedReaders(reads, changes);
    if (!invalidated) {
        return std::unexpected(invalidated.error());
    }
    return invalidated->size();
}
} // namespace

std::expected<bool, execution::ExecutionFailure> RefinementBindings::repair(
    const execution::detail::ExecutionGroup<physical::RefinementGraph>& group, const world::MatterView& base,
    world::MatterView& matter, execution::ExecutionCounts& counts) {
    using Graph = physical::RefinementGraph;
    constexpr auto planField = simulation::graph::detail::findField(Graph::plan, "selectedRefinements");
    constexpr auto settlementField = simulation::graph::detail::findField(Graph::plan, "settledRefinementFluxes");
    constexpr auto fluxField = simulation::graph::detail::findField(Graph::plan, "proposedRefinementFluxes");
    constexpr auto planner = Graph::plan.fields[planField].producer;
    constexpr auto fluxProducer = Graph::plan.fields[fluxField].producer;
    constexpr auto settlement = Graph::plan.fields[settlementField].producer;
    if (!group.complete[planner] || !group.complete[fluxProducer] || group.complete[settlement]) {
        return false;
    }
    const auto& output = execution::detail::outputAt<planField>(group.results);
    if (!output.value) {
        return execution::detail::reject(group.occurrences[planner], output.value.error());
    }
    const auto& flux = execution::detail::outputAt<fluxField>(group.results);
    const auto* cut = group.cut ? &group.cut->position : nullptr;
    auto repaired = repairPlan(**output.value, flux.value ? flux.value->get() : nullptr, cut, base, matter, counts);
    if (!repaired) {
        return execution::detail::reject(group.occurrences[planner], repaired.error());
    }
    return *repaired;
}

std::expected<bool, std::string> RefinementBindings::repairPlan(const physical::RefinementPlan& plan,
                                                                const physical::RefinementFluxBatch* flux,
                                                                const simulation::interval::IntervalPosition* cut,
                                                                const world::MatterView& base,
                                                                world::MatterView& matter,
                                                                execution::ExecutionCounts& counts) {
    if (plan.source != matter) {
        return std::unexpected("refinement plan came from a superseded matter view");
    }
    const auto& selected = plan.selection.selected;
    auto next = *parameters;
    next.remaining.work -= plan.candidateTests;
    counts.refinementWork += plan.candidateTests;
    if (selected.empty()) {
        if (auto result = rememberDeferrals(plan, base, counts); !result) {
            return std::unexpected(result.error());
        }
        next.remaining.stateBytes = limits.budget.stateBytes - deferralBytes;
        parameters = std::make_shared<const physical::RefinementParameters>(std::move(next));
        return false;
    }
    if (cut) {
        const auto boundary = simulation::interval::positionIdentity(*cut);
        if (!boundary) {
            return std::unexpected("invalid refinement cut boundary");
        }
        next.pendingCutBoundaries = plan.knownCutBoundaries;
        std::erase(next.pendingCutBoundaries, *boundary);
        if (next.remaining.work == 0) {
            return std::unexpected("temporal refinement exceeds the sample refinement work limit");
        }
        --next.remaining.work;
        ++counts.refinementWork;
        parameters = std::make_shared<const physical::RefinementParameters>(std::move(next));
        return false;
    }
    if (counts.spatialRepairs >= limits.maximumSpatialRepairs) {
        return std::unexpected("sample spatial repair limit exhausted");
    }
    std::vector<std::uint32_t> owners;
    for (const auto index : selected) {
        if (const auto& support = plan.owners[index]) {
            const auto& requestOwners = *support;
            owners.insert(owners.end(), requestOwners.begin(), requestOwners.end());
        }
    }
    std::ranges::sort(owners);
    owners.erase(std::ranges::unique(owners).begin(), owners.end());
    if (owners.empty()) {
        return std::unexpected("selected spatial refinement has no material owners");
    }
    if (owners.size() > next.remaining.work) {
        return std::unexpected("spatial refinement owner limit exhausted");
    }
    auto refined = world::refineMatter(matter, owners, limits.matter);
    if (!refined) {
        return std::unexpected(refined.error());
    }
    if (refined->source != matter || refined->matter == matter ||
        refined->matter->fields->revision != matter->fields->revision) {
        return std::unexpected("invalid private material refinement");
    }
    const auto& actual = refined->work;
    const std::uint64_t work = actual.parentsSplit + actual.childrenValidated + actual.indexReferencesBuilt;
    if (work > next.remaining.work) {
        return std::unexpected("private material refinement exceeds the sample refinement work limit");
    }
    const auto bytes = retainedMatterBytes({base.get(), matter.get()}) + actual.peakCandidateBytes +
                       owners.capacity() * sizeof(std::uint32_t);
    if (!recordFootprint(bytes, counts)) {
        return std::unexpected("private material refinement exceeds the sample refinement state limit");
    }
    const auto readers = affectedReaders(plan, flux, *refined);
    if (!readers) {
        return std::unexpected(readers.error());
    }
    // The full coupled trial is restarted. The revised view changes the identity of every point-based result,
    // including the speculative flux proposal that may have read a wider box in another area.
    matter = std::move(refined->matter);
    next.remaining.work -= work;
    parameters = std::make_shared<const physical::RefinementParameters>(std::move(next));
    ++counts.spatialRepairs;
    counts.refinementWork += work;
    counts.refinedParents += actual.parentsSplit;
    counts.invalidatedReaders += *readers;
    counts.copiedFieldBytes += actual.copiedFieldBytes;
    return true;
}
} // namespace derivean::engine::refinement
