#include "planet-run/schema/PlanetBindings.hpp"
#include "motion-graph/fn/RecordMotion.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-run/fn/GravitationalRemapAllowance.hpp"
#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include "refinement-execution/fn/RetainedMatterBytes.hpp"
#include <cmath>
#include <format>

namespace derivean::engine::planetRun {
std::expected<void, std::string> PlanetBindings::validateBase(const world::MatterView& base) const {
    if (auto result = refinementBinding.validateBase(base); !result) {
        return result;
    }
    const auto& mechanics = derivation.mechanics;
    if (derivation.source != base || !mechanics.field || mechanics.field->fields != base->fields ||
        layerByPoint.size() != base->fields->extents.size() || mechanics.volumes.size() != layerByPoint.size()) {
        return std::unexpected("Planet source, gravity or layer mapping does not match the leased matter");
    }
    if (!std::isfinite(mechanics.potentialEnergyJoules) || mechanics.potentialEnergyJoules >= 0) {
        return std::unexpected("Invalid gravitational potential energy in joules");
    }
    if (!derivation.motionLimits.maximumSubsteps) {
        return std::unexpected("No motion substeps available for this sample");
    }
    return {};
}

std::expected<bool, execution::ExecutionFailure> PlanetBindings::repair(
    const execution::detail::ExecutionGroup<PlanetGraph>& group, const world::MatterView& base,
    world::MatterView& matter, execution::ExecutionCounts& counts) {
    constexpr auto decision = simulation::graph::detail::findField(PlanetGraph::plan, "motionDecision");
    constexpr auto motionNode = PlanetGraph::plan.fields[decision].producer;
    if (group.complete[motionNode] && group.cut) {
        const auto& occurrence = group.occurrences[motionNode];
        const auto& parameters = *refinementBinding.parameters;
        if (!parameters.remaining.work ||
            history.report.substeps + parameters.pendingIntervals + 2 > derivation.motionLimits.maximumSubsteps) {
            const auto& reason = execution::detail::outputAt<decision>(group.results).value.reason;
            return execution::detail::reject(occurrence, "Motion subdivision budget exhausted. " + reason);
        }
        auto next = parameters;
        --next.remaining.work;
        ++counts.refinementWork;
        ++history.report.rejectedSubsteps;
        refinementBinding.parameters =
            std::make_shared<const simulation::refinement::RefinementParameters>(std::move(next));
        return false;
    }

    std::vector<world::MatterPartitionChange> changes;
    const auto repaired = refinementBinding.repair(group, base, matter, counts, &changes);
    if (!repaired || !*repaired) {
        return repaired;
    }
    constexpr auto plan = simulation::graph::detail::findField(PlanetGraph::plan, "selectedRefinements");
    const auto& occurrence = group.occurrences[PlanetGraph::plan.fields[plan].producer];
    if (endpoint) {
        return execution::detail::reject(occurrence, "Cannot assign prior integrated work to newly split owners");
    }
    if (auto layers = extendPlanetLayers(layerByPoint, changes, matter->fields->extents.size()); !layers) {
        return execution::detail::reject(occurrence, layers.error());
    }
    return true;
}

std::expected<void, std::string> PlanetBindings::applyMotion(const motion::MotionOutput& output,
                                                             const world::MatterView& base, world::MatterView& matter,
                                                             execution::ExecutionCounts& counts) {
    if (!output.value || output.value->source != matter || !output.value->result.matter ||
        !output.value->result.matter->fields) {
        return std::unexpected("Missing or superseded motion trial");
    }
    const auto& result = output.value->result;
    const auto& fields = result.matter->fields;
    const auto count = fields->extents.size();
    if (count != layerByPoint.size() || count != result.material.size() || count != result.mechanics.volumes.size() ||
        !result.mechanics.field || result.mechanics.field->fields != fields ||
        fields->revision != base->fields->revision || fields->componentOffsets != matter->fields->componentOffsets ||
        fields->components != matter->fields->components) {
        return std::unexpected("Motion changed owner identity or returned unrelated S04 or S05 fields");
    }
    if (history.report.substeps >= derivation.motionLimits.maximumSubsteps) {
        return std::unexpected("Motion substep limit exhausted");
    }

    const auto bytes = refinement::retainedMatterBytes(
        {base.get(), endpoint ? endpoint->source.get() : base.get(), matter.get(), result.matter.get()});
    if (!refinementBinding.recordFootprint(bytes, counts)) {
        return std::unexpected("Private motion projection exceeds the sample state limit");
    }

    // S09e checks the conservative restriction. Compare binding energy before starting the drift.
    if (!endpoint && matter != base) {
        auto gravity = motion::evaluateMotionGravity(matter->fields, derivation.cancellation);
        if (!gravity) {
            return std::unexpected(gravity.error().reason);
        }
        const auto before = derivation.mechanics.potentialEnergyJoules;
        const auto after = gravity->mechanics.potentialEnergyJoules;
        remapAllowanceJoules = gravitationalRemapAllowanceJoules(before);
        if (!(std::abs(after - before) <= *remapAllowanceJoules)) {
            return std::unexpected(std::format("Remap changed binding energy from {} to {} J, limit {} J", before,
                                               after, *remapAllowanceJoules));
        }
        derivation.mechanics = std::move(gravity->mechanics);
    }

    const auto& root = refinementBinding.parameters->physical;
    if (auto recorded = motion::recordMotion(history, root, derivation.mechanics, *output.value); !recorded) {
        return recorded;
    }
    endpoint = output.value;
    matter = result.matter;
    return {};
}

std::expected<world::MatterView, std::string> PlanetBindings::preparePublication(
    const world::MatterView& base, const world::MatterView& candidate, execution::ExecutionCounts& counts) const {
    if (derivation.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (!endpoint || candidate != endpoint->result.matter ||
        history.coveredSeconds != refinementBinding.parameters->physical.durationSeconds ||
        history.report.substeps != counts.acceptedIntervals) {
        return std::unexpected("Motion did not cover the complete physical sample");
    }
    return refinementBinding.preparePublication(base, candidate, counts);
}
} // namespace derivean::engine::planetRun
