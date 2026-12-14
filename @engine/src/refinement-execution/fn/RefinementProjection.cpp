#include "refinement-execution/schema/RefinementBindings.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::refinement {
namespace {
std::expected<world::MatterView, std::string> replaceFields(
    const world::MatterView& source, std::span<const simulation::transfer::RefinementFluxPoint> replacements,
    std::uint64_t revision) {
    const auto& fields = *source->fields;
    std::vector<world::MaterialPointInput> points;
    points.reserve(fields.extents.size());
    auto replacement = replacements.begin();
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        if (replacement != replacements.end() && replacement->point == point) {
            if (replacement->material.extent.cornersMeters != fields.extents[point].cornersMeters) {
                return std::unexpected("refinement flux changed its material support");
            }
            points.push_back(replacement->material);
            ++replacement;
        } else {
            const auto components = world::pointComponents(fields, point);
            const auto gradients = world::pointFieldGradients(fields, point);
            points.push_back({fields.extents[point],
                              {components.begin(), components.end()},
                              fields.internalEnergyJoules[point],
                              fields.momentumKilogramMetersPerSecond[point],
                              {gradients.begin(), gradients.end()}});
        }
    }
    if (replacement != replacements.end()) {
        return std::unexpected("refinement flux replacements have invalid point identities or order");
    }
    auto projected = world::assembleMaterialFields(points, revision);
    if (!projected) {
        return std::unexpected(projected.error());
    }
    // Every output point kept its exact original support and index.
    return std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(*projected), source->layout, source->entries});
}

std::uint64_t workingBytes(const world::MatterView& matter) {
    return world::materialStorageBytes(*matter->fields) + world::indexStorageBytes(*matter);
}

std::uint64_t copiedBytes(const world::MatterView& matter) {
    return world::materialStorageBytes(*matter->fields) +
           matter->fields->extents.size() * sizeof(world::MaterialPointInput);
}
} // namespace

std::expected<void, std::string> RefinementBindings::applySettlement(const physical::SettlementOutput& output,
                                                                     world::MatterView& matter) const {
    if (!output.value) {
        return std::unexpected(output.value.error());
    }
    const auto& settlement = **output.value;
    if (settlement.source != matter) {
        return std::unexpected("refinement flux settlement came from a superseded matter view");
    }
    if (settlement.replacements.empty()) {
        return {};
    }
    auto replacement = replaceFields(matter, settlement.replacements, matter->fields->revision);
    if (!replacement) {
        return std::unexpected(replacement.error());
    }
    matter = std::move(*replacement);
    return {};
}

std::expected<void, std::string> RefinementBindings::recordProjection(const world::MatterView& before,
                                                                      const world::MatterView& after,
                                                                      execution::ExecutionCounts& counts) {
    if (before == after) {
        return {};
    }
    const auto candidateBytes = workingBytes(before) + copiedBytes(after) + workingBytes(after) + deferralBytes;
    if (candidateBytes > limits.budget.stateBytes) {
        return std::unexpected("private flux projection exceeds the sample refinement state limit");
    }
    const auto work = after->fields->extents.size() + after->entries.size();
    if (work > parameters->remaining.work) {
        return std::unexpected("private flux projection exceeds the sample refinement work limit");
    }
    auto next = *parameters;
    next.remaining.work -= work;
    parameters = std::make_shared<const physical::RefinementParameters>(std::move(next));
    counts.refinementWork += work;
    counts.copiedFieldBytes += copiedBytes(after);
    counts.peakCandidateBytes = std::max(counts.peakCandidateBytes, candidateBytes);
    return {};
}

std::expected<world::MatterView, std::string> RefinementBindings::preparePublication(
    const world::MatterView& base, const world::MatterView& candidate, execution::ExecutionCounts& counts) const {
    const auto work = candidate->fields->extents.size() + candidate->entries.size();
    if (work > parameters->remaining.work) {
        return std::unexpected("refinement publication exceeds the sample refinement work limit");
    }
    auto fields = std::make_shared<world::MaterialFields>(*candidate->fields);
    fields->revision = base->fields->revision + 1;
    auto published = std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(fields), candidate->layout, candidate->entries});
    const auto retainedBaseBytes = base == candidate ? 0 : workingBytes(base);
    const auto candidateBytes = retainedBaseBytes + workingBytes(candidate) + workingBytes(published) + deferralBytes;
    if (candidateBytes > limits.budget.stateBytes) {
        return std::unexpected("refinement publication exceeds the sample refinement state limit");
    }
    counts.refinementWork += work;
    counts.copiedFieldBytes += world::materialStorageBytes(*published->fields);
    counts.peakCandidateBytes = std::max(counts.peakCandidateBytes, candidateBytes);
    return published;
}
} // namespace derivean::engine::refinement
