#include "planet-run/schema/PlanetBindings.hpp"
#include "motion-graph/fn/RecordMotion.hpp"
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
    constexpr auto plan = simulation::graph::detail::findField(PlanetGraph::plan, "selectedRefinements");
    constexpr auto planner = PlanetGraph::plan.fields[plan].producer;
    if (history.report.substeps && group.complete[planner] && !group.cut) {
        const auto& selected = execution::detail::outputAt<plan>(group.results).value;
        if (selected && !(*selected)->selection.selected.empty()) {
            return execution::detail::reject(group.occurrences[planner],
                                             "Cannot assign prior integrated work to newly split owners");
        }
    }

    // S09e resolves the plan before settlement. Only a settled inventory can reach the motion node.
    std::vector<world::MatterPartitionChange> changes;
    const auto repaired = refinementBinding.repair(group, base, matter, counts, &changes);
    if (!repaired) {
        return repaired;
    }
    if (*repaired) {
        materialTrials.clear();
        stage.reset();
        consecutiveCuts = 0;
        if (auto layers = extendPlanetLayers(layerByPoint, changes, matter->fields->extents.size()); !layers) {
            return execution::detail::reject(group.occurrences[planner], layers.error());
        }
        return true;
    }

    constexpr auto decision = simulation::graph::detail::findField(PlanetGraph::plan, "motionDecision");
    constexpr auto motionNode = PlanetGraph::plan.fields[decision].producer;
    if (group.cut && group.cut->requester == motionNode && group.complete[motionNode] &&
        execution::detail::outputAt<decision>(group.results).value.action ==
            simulation::graph::CalculationAction::split) {
        const auto& occurrence = group.occurrences[motionNode];
        const auto& parameters = *refinementBinding.parameters;
        constexpr auto trial = simulation::graph::detail::findField(PlanetGraph::plan, "motionTrial");
        const auto& cut = execution::detail::outputAt<trial>(group.results).value;
        if (!cut || cut->step || !cut->source || cut->source->matter != matter) {
            return execution::detail::reject(occurrence, "Motion cut lost its initial state");
        }
        const auto& reason = execution::detail::outputAt<decision>(group.results).value.reason;
        // Match the law's retry bound for a single unchanged interval start.
        if (++consecutiveCuts > 24 || !parameters.remaining.work ||
            history.report.substeps + parameters.pendingIntervals + 2 > derivation.motionLimits.maximumSubsteps) {
            return execution::detail::reject(occurrence, "Motion subdivision budget exhausted. " + reason);
        }
        if (cut->materialLimit) {
            materialTrials.emplace_back(cut->physical.beginSeconds + cut->physical.durationSeconds,
                                        execution::ExecutionFailure{occurrence, reason});
        }
        stage = cut->source;
        auto next = parameters;
        --next.remaining.work;
        ++counts.refinementWork;
        ++history.report.rejectedSubsteps;
        refinementBinding.parameters =
            std::make_shared<const simulation::refinement::RefinementParameters>(std::move(next));
    }
    return false;
}

std::expected<void, std::string> PlanetBindings::applyMotion(const motion::MotionOutput& output,
                                                             const world::MatterView& base, world::MatterView& matter,
                                                             execution::ExecutionCounts& counts) {
    if (!output.value || !output.value->source || output.value->source->matter != matter || !output.value->step ||
        !output.value->step->end.matter || !output.value->step->end.matter->fields) {
        return std::unexpected("Missing or superseded motion trial");
    }
    const auto& result = output.value->step->end;
    const auto& mechanics = result.gravity.mechanics;
    const auto& fields = result.matter->fields;
    const auto count = fields->extents.size();
    if (count != layerByPoint.size() || count != result.material.states.size() || count != mechanics.volumes.size() ||
        !mechanics.field || mechanics.field->fields != fields || fields->revision != base->fields->revision ||
        fields->componentOffsets != matter->fields->componentOffsets ||
        fields->components != matter->fields->components) {
        return std::unexpected("Motion changed owner identity or returned unrelated S04 or S05 fields");
    }
    if (history.report.substeps >= derivation.motionLimits.maximumSubsteps) {
        return std::unexpected("Motion substep limit exhausted");
    }

    const auto bytes =
        refinement::retainedMatterBytes({base.get(), derivation.source.get(), matter.get(), result.matter.get()});
    if (!refinementBinding.recordFootprint(bytes, counts)) {
        return std::unexpected("Private motion projection exceeds the sample state limit");
    }

    // S09e checks the conservative restriction. Compare binding energy before starting the drift.
    if (!history.report.substeps && matter != base) {
        const auto& remapped = output.value->source->gravity.mechanics;
        const auto before = derivation.mechanics.potentialEnergyJoules;
        const auto after = remapped.potentialEnergyJoules;
        remapAllowanceJoules = gravitationalRemapAllowanceJoules(before);
        if (!(std::abs(after - before) <= *remapAllowanceJoules)) {
            return std::unexpected(std::format("Remap changed binding energy from {} to {} J, limit {} J", before,
                                               after, *remapAllowanceJoules));
        }
        derivation.mechanics = remapped;
        derivation.source = matter;
    }

    const auto& root = refinementBinding.parameters->physical;
    if (auto recorded = motion::recordMotion(history, root, derivation.mechanics, *output.value); !recorded) {
        return recorded;
    }
    while (!materialTrials.empty() && materialTrials.back().first <= root.beginSeconds + history.coveredSeconds) {
        materialTrials.pop_back();
    }
    previous = matter;
    // Alias only this completed step. Retaining the source as well would chain all preceding stages.
    stage = {output.value->step, &result};
    consecutiveCuts = 0;
    matter = result.matter;
    return {};
}

std::expected<world::MatterView, std::string> PlanetBindings::preparePublication(
    const world::MatterView& base, const world::MatterView& candidate, execution::ExecutionCounts& counts) const {
    if (derivation.cancellation.stop_requested()) {
        return std::unexpected("Planet calculation cancelled");
    }
    if (!stage || candidate != stage->matter ||
        history.coveredSeconds != refinementBinding.parameters->physical.durationSeconds ||
        history.report.substeps != counts.acceptedIntervals) {
        return std::unexpected("Motion did not cover the complete physical sample");
    }
    auto publication = refinementBinding.preparePublication(base, candidate, counts);
    if (publication &&
        !refinementBinding.recordFootprint(
            refinement::retainedMatterBytes({base.get(), derivation.source.get(), candidate.get(), publication->get()}),
            counts)) {
        return std::unexpected("Motion publication exceeds the sample state limit");
    }
    return publication;
}
} // namespace derivean::engine::planetRun
