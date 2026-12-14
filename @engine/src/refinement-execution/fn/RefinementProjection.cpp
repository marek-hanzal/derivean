#include "refinement-execution/schema/RefinementBindings.hpp"

#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refined-inventory/fn/BuildRefinedInventory.hpp"
#include "refinement-execution/fn/RetainedMatterBytes.hpp"
#include "refinement-execution/schema/MaterialProjectionStorage.hpp"
#include "refinement-flux/schema/RefinementFluxPoint.hpp"
#include "refinement-graph/fn/MatterCopyWork.hpp"
#include "refinement-graph/fn/RefinementGraph.hpp"
#include "refinement-graph/schema/RefinementSettlement.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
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
std::uint64_t materialVectorsBytes(const world::MaterialPointInput& material) {
    return material.components.capacity() * sizeof(world::ComponentMass) +
           material.fieldGradients.capacity() * sizeof(world::MaterialFieldGradient);
}

std::uint64_t replacementBytes(const physical::RefinementSettlement& settlement) {
    auto bytes =
        sizeof(settlement) + settlement.replacements.capacity() * sizeof(simulation::transfer::RefinementFluxPoint);
    for (const auto& point : settlement.replacements) {
        bytes += materialVectorsBytes(point.material);
    }
    return bytes;
}

std::expected<world::MatterView, std::string> replaceFields(
    const world::MatterView& source, std::span<const simulation::transfer::RefinementFluxPoint> replacements,
    MaterialProjectionStorage& storage) {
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
    storage.scratchBytes = points.capacity() * sizeof(world::MaterialPointInput);
    for (const auto& point : points) {
        storage.scratchBytes += materialVectorsBytes(point);
        storage.copiedFieldBytes += sizeof(point.extent) + sizeof(point.internalEnergyJoules) +
                                    sizeof(point.momentumKilogramMetersPerSecond) +
                                    point.components.size() * sizeof(world::ComponentMass) +
                                    point.fieldGradients.size() * sizeof(world::MaterialFieldGradient);
    }
    auto projected = world::assembleMaterialFields(points, fields.revision);
    if (!projected) {
        return std::unexpected(projected.error());
    }
    // Every output point kept its exact original support and index.
    return std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(*projected), source->layout, source->entries});
}

} // namespace

std::expected<void, std::string> RefinementBindings::applySettlement(const physical::SettlementOutput& output,
                                                                     const world::MatterView& base,
                                                                     world::MatterView& matter,
                                                                     execution::ExecutionCounts& counts) {
    if (!output.value) {
        return std::unexpected(output.value.error());
    }
    const auto& settlement = **output.value;
    if (settlement.source != matter) {
        return std::unexpected("refinement flux settlement came from a superseded matter view");
    }
    const auto sparseBytes = replacementBytes(settlement);
    const auto inputBytes = retainedMatterBytes({base.get(), matter.get()}) + sparseBytes;
    if (!recordFootprint(inputBytes, counts)) {
        return std::unexpected("private flux projection exceeds the sample refinement state limit");
    }
    if (settlement.replacements.empty()) {
        return {};
    }
    const auto work = physical::matterCopyWork(*matter);
    if (work > parameters->remaining.work) {
        return std::unexpected("private flux projection exceeds the sample refinement work limit");
    }
    const auto minimumScratchBytes = matter->fields->extents.size() * sizeof(world::MaterialPointInput);
    if (minimumScratchBytes > limits.budget.stateBytes - deferralBytes - inputBytes) {
        return std::unexpected("private flux projection exceeds the sample refinement state limit");
    }
    MaterialProjectionStorage storage;
    auto replacement = replaceFields(matter, settlement.replacements, storage);
    if (!replacement) {
        return std::unexpected(replacement.error());
    }
    const auto bytes =
        retainedMatterBytes({base.get(), matter.get(), replacement->get()}) + storage.scratchBytes + sparseBytes;
    if (!recordFootprint(bytes, counts)) {
        return std::unexpected("private flux projection exceeds the sample refinement state limit");
    }
    auto next = *parameters;
    next.remaining.work -= work;
    parameters = std::make_shared<const physical::RefinementParameters>(std::move(next));
    counts.refinementWork += work;
    counts.copiedFieldBytes += world::fieldPayloadBytes(*(*replacement)->fields) + storage.copiedFieldBytes;
    matter = std::move(*replacement);
    return {};
}

std::expected<world::MatterView, std::string> RefinementBindings::preparePublication(
    const world::MatterView& base, const world::MatterView& candidate, execution::ExecutionCounts& counts) const {
    const auto work = physical::matterCopyWork(*candidate);
    if (work > parameters->remaining.work) {
        return std::unexpected("refinement publication exceeds the sample refinement work limit");
    }
    auto fields = std::make_shared<world::MaterialFields>(*candidate->fields);
    fields->revision = base->fields->revision + 1;
    auto published = std::make_shared<const world::MatterSnapshot>(
        world::MatterSnapshot{std::move(fields), candidate->layout, candidate->entries});
    if (!recordFootprint(retainedMatterBytes({base.get(), candidate.get(), published.get()}), counts)) {
        return std::unexpected("refinement publication exceeds the sample refinement state limit");
    }
    counts.refinementWork += work;
    counts.copiedFieldBytes += world::fieldPayloadBytes(*published->fields);
    return published;
}
} // namespace derivean::engine::refinement
