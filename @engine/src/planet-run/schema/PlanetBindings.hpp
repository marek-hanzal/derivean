#pragma once
#include "motion-graph/schema/MotionHistory.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "planet-run/schema/PlanetDerivation.hpp"
#include "refinement-execution/fn/RepairRefinement.hpp"
#include <utility>

namespace derivean::engine::planetRun {
namespace motion = simulation::motion;

struct PlanetBindings {
  private:
    refinement::RefinementBindings refinementBinding;
    PlanetDerivation derivation;
    std::weak_ptr<const world::MatterSnapshot> previous;
    std::size_t consecutiveCuts = 0;
    // Each pending parent trial can have a different S04 failure. Discard it when both children resolve.
    std::vector<std::pair<simulation::time::ExactSeconds, execution::ExecutionFailure>> materialTrials;

    std::expected<void, std::string> applyMotion(const motion::MotionOutput& output, const world::MatterView& base,
                                                 world::MatterView& matter, execution::ExecutionCounts& counts);

  public:
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<PlanetGraph, PlanetBindings>;

    std::vector<std::size_t> layerByPoint;
    motion::MotionHistory history;
    std::shared_ptr<const motion::MotionStage> stage;
    std::optional<double> remapAllowanceJoules;

    PlanetBindings(std::shared_ptr<const simulation::refinement::RefinementParameters> parameters,
                   refinement::RefinementLimits limits, PlanetDerivation inputs)
        : refinementBinding{std::move(parameters), limits}, derivation{std::move(inputs)} {
        if (derivation.layerByPoint) {
            layerByPoint = *derivation.layerByPoint;
        }
    }

    template <class Input, class Continuation>
    auto read(std::type_identity<Input> input, const execution::WorkingState<Continuation>& state,
              const execution::Occurrence& occurrence) const
        -> decltype(refinementBinding.read(input, state, occurrence)) {
        return refinementBinding.read(input, state, occurrence);
    }

    std::expected<motion::MotionAccuracyLimits, std::string> read(std::type_identity<motion::MotionAccuracyLimits>,
                                                                  const auto&, const execution::Occurrence&) const {
        auto limits = derivation.motionLimits;
        const auto reserved = history.report.substeps + refinementBinding.parameters->pendingIntervals;
        if (reserved >= limits.maximumSubsteps) {
            return std::unexpected("No motion substeps left for this interval");
        }
        limits.maximumSubsteps -= reserved;
        return motion::MotionAccuracyLimits{limits};
    }

    std::expected<motion::MotionStart, std::string> read(std::type_identity<motion::MotionStart>, const auto&,
                                                         const execution::Occurrence&) const {
        return motion::MotionStart{stage};
    }

    std::expected<motion::MotionCancellation, std::string> read(std::type_identity<motion::MotionCancellation>,
                                                                const auto&, const execution::Occurrence&) const {
        return motion::MotionCancellation{derivation.cancellation};
    }

    [[nodiscard]] const execution::ExecutionFailure* unresolvedMaterialTrial() const {
        return materialTrials.empty() ? nullptr : &materialTrials.back().second;
    }

    [[nodiscard]] const world::MaterialFields* motionStart() const {
        const auto& field = derivation.mechanics.field;
        return field ? field->fields.get() : nullptr;
    }

    std::expected<void, std::string> validateBase(const world::MatterView& base) const;

    std::expected<void, std::string> validateFrame(const simulation::time::PhysicalInterval& interval,
                                                   const std::vector<execution::Activation>& roots) const {
        return refinementBinding.validateFrame(interval, roots);
    }

    std::expected<void, std::string> validate(const auto& before, const auto& after) const {
        if (!stage || previous.lock() != before.matter || stage->matter != after.matter) {
            return std::unexpected("Motion projection did not bind both interval endpoints");
        }
        return refinementBinding.validate(before, after);
    }

    std::expected<bool, execution::ExecutionFailure> repair(const execution::detail::ExecutionGroup<PlanetGraph>& group,
                                                            const world::MatterView& base, world::MatterView& matter,
                                                            execution::ExecutionCounts& counts);

    void setPendingIntervals(std::size_t pendingIntervals) {
        refinementBinding.setPendingIntervals(pendingIntervals);
    }

    std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const {
        return refinementBinding.evaluationsRemaining(counts);
    }

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts& counts) const;

    template <class Output, class Continuation>
    std::expected<void, std::string> apply(const Output& output, const world::MatterView& base,
                                           execution::WorkingState<Continuation>& state,
                                           execution::ExecutionCounts& counts) {
        if constexpr (std::same_as<Output, motion::MotionOutput>) {
            return applyMotion(output, base, state.matter, counts);
        } else {
            return refinementBinding.apply(output, base, state, counts);
        }
    }
};
} // namespace derivean::engine::planetRun
