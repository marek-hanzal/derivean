#include "refinement-execution/schema/RefinementBindings.hpp"

#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "spatial-dependency/fn/InvalidatedReaders.hpp"
#include "spatial-dependency/schema/SpatialChange.hpp"
#include "spatial-dependency/schema/SpatialRead.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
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

std::expected<bool, std::string> RefinementBindings::repairPlan(const physical::RefinementPlan& plan,
                                                                const physical::RefinementFluxBatch* flux,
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
        if (auto result = rememberDeferrals(plan, counts); !result) {
            return std::unexpected(result.error());
        }
        next.remaining.stateBytes = limits.budget.stateBytes - deferralBytes;
        parameters = std::make_shared<const physical::RefinementParameters>(std::move(next));
        return false;
    }
    const auto axis = plan.candidates[selected.front()].request.change.axis;
    if (axis == physical::RefinementAxis::time) {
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
        if (plan.candidates[index].request.change.axis == physical::RefinementAxis::space) {
            const auto& requestOwners = *plan.owners[index];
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
    const std::uint64_t bytes = world::materialStorageBytes(*matter->fields) + world::indexStorageBytes(*matter) +
                                actual.candidateFieldBytes + actual.candidateIndexBytes + actual.partitionChangeBytes +
                                deferralBytes;
    if (bytes > limits.budget.stateBytes) {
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
    counts.peakCandidateBytes = std::max(counts.peakCandidateBytes, bytes);
    return true;
}
} // namespace derivean::engine::refinement
