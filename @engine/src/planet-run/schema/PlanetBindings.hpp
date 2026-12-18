#pragma once
#include "calculation-execution/schema/Activation.hpp"
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include "calculation-execution/schema/ExecutionFailure.hpp"
#include "calculation-execution/schema/ExecutionGroup.hpp"
#include "calculation-execution/schema/SpatialFieldProjectionFor.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/fn/PlanetGraph.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <stop_token>
#include <string>
#include <type_traits>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::history {
class CausalHistoryLedger;
} // namespace derivean::simulation::history

namespace derivean::engine::planetRun {
struct PlanetBindings {
    using SpatialFieldProjection = execution::SpatialFieldProjectionFor<PlanetGraph, PlanetBindings>;

    std::stop_token cancellation{};
    simulation::time::PhysicalInterval physicalInterval{};
    std::shared_ptr<const std::vector<simulation::thermodynamics::ThermodynamicState>> initialMaterial{};
    core::WorkQueue* workQueue = nullptr;
    simulation::history::CausalHistoryLedger* historyLedger = nullptr;
    std::uint64_t historyRunIdentifier = 0U;
    std::uint64_t historyPublishSequence = 0U;
    simulation::planetInitialization::PhysicsStage physicsStage =
        simulation::planetInitialization::PhysicsStage::FullImpacts;
    std::shared_ptr<const std::vector<simulation::thermodynamics::ThermodynamicState>> material{};
    std::shared_ptr<const simulation::thermalEvolution::ThermalEnergyLedger> firstHalfThermalLedger{};
    std::shared_ptr<const simulation::thermalEvolution::ThermalEnergyLedger> secondHalfThermalLedger{};
    std::shared_ptr<const simulation::thermalEvolution::ThermalEnergyLedger> thermalLedger{};
    std::shared_ptr<const simulation::radialMechanics::RadialMechanicsLedger> radialLedger{};
    std::shared_ptr<const simulation::crustalTectonics::TectonicsLedger> tectonicsLedger{};
    std::shared_ptr<const simulation::crustalTectonics::TectonicSurfaceState> tectonicSurface{};
    std::shared_ptr<const simulation::crustalTectonics::PlanetaryMorphologyMemory> morphologyMemory{};
    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurface{};
    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowLedger> surfaceFlowLedger{};

    template <class Continuation>
    std::expected<CommittedFields, std::string> read(std::type_identity<CommittedFields>,
                                                     const execution::WorkingState<Continuation>& state,
                                                     const execution::Occurrence&) const {
        if (!state.matter || !state.matter->fields) {
            return std::unexpected("Planet step requires committed material fields");
        }
        return CommittedFields{state.matter->fields};
    }

    template <class Continuation>
    std::expected<CommittedMaterial, std::string> read(std::type_identity<CommittedMaterial>,
                                                       const execution::WorkingState<Continuation>&,
                                                       const execution::Occurrence&) const {
        if (!initialMaterial) {
            return std::unexpected("Planet step requires committed thermodynamic states");
        }
        return CommittedMaterial{initialMaterial};
    }

    template <class Continuation>
    std::expected<CommittedMorphologyMemory, std::string> read(std::type_identity<CommittedMorphologyMemory>,
                                                               const execution::WorkingState<Continuation>& state,
                                                               const execution::Occurrence&) const {
        return CommittedMorphologyMemory{state.continuation.morphologyMemory};
    }

    template <class Continuation>
    std::expected<CommittedCrustalSurface, std::string> read(std::type_identity<CommittedCrustalSurface>,
                                                             const execution::WorkingState<Continuation>& state,
                                                             const execution::Occurrence&) const {
        return CommittedCrustalSurface{state.continuation.crustalSurface};
    }

    template <class Continuation>
    std::expected<StepContext, std::string> read(std::type_identity<StepContext>,
                                                 const execution::WorkingState<Continuation>&,
                                                 const execution::Occurrence& occurrence) const {
        return StepContext{{occurrence.area, occurrence.interval, physicalInterval,
                            simulation::thermalEvolution::defaultNewtonRelativeTolerance, workQueue, historyLedger,
                            historyRunIdentifier, historyPublishSequence, physicsStage}};
    }

    template <class Continuation>
    std::expected<StepCancellation, std::string> read(std::type_identity<StepCancellation>,
                                                      const execution::WorkingState<Continuation>&,
                                                      const execution::Occurrence&) const {
        return StepCancellation{cancellation};
    }

    std::expected<void, std::string> validateFrame(const simulation::time::PhysicalInterval& interval,
                                                   const std::vector<execution::Activation>& roots) const;

    std::expected<void, std::string> validateBase(const world::MatterView& base) const;

    std::expected<bool, execution::ExecutionFailure> repair(const execution::detail::ExecutionGroup<PlanetGraph>&,
                                                            const world::MatterView&, world::MatterView&,
                                                            execution::ExecutionCounts&) {
        return false;
    }

    void setPendingIntervals(std::size_t) {
    }

    [[nodiscard]] std::uint64_t evaluationsRemaining(const execution::ExecutionCounts& counts) const {
        constexpr std::uint64_t evaluationLimit = 64;
        return counts.evaluations < evaluationLimit ? evaluationLimit - counts.evaluations : 0;
    }

    std::expected<void, std::string> validatePlanetStep(const world::MatterView& beforeMatter,
                                                        const world::MatterView& afterMatter) const;

    template <class Continuation>
    std::expected<void, std::string> validate(const execution::WorkingState<Continuation>& before,
                                              const execution::WorkingState<Continuation>& after) const {
        return validatePlanetStep(before.matter, after.matter);
    }

    void refreshCombinedThermalLedger();

    std::expected<world::MatterView, std::string> preparePublication(const world::MatterView& base,
                                                                     const world::MatterView& candidate,
                                                                     execution::ExecutionCounts& counts) const;

    template <class Output, class Continuation>
    std::expected<void, std::string> apply(const Output& output, const world::MatterView& base,
                                           execution::WorkingState<Continuation>& candidate,
                                           execution::ExecutionCounts& counts) {
        if constexpr (std::same_as<Output, EvolvedFields>) {
            if (!output.value || !base) {
                return std::unexpected("Missing evolved material fields");
            }
            candidate.matter = std::make_shared<const world::MatterSnapshot>(
                world::MatterSnapshot{output.value, base->grid, base->surfaceBvh, base->reference});
            counts.copiedFieldBytes += world::cellCount(*output.value) * sizeof(double);
        } else if constexpr (std::same_as<Output, RecoveredMaterial>) {
            if (!output.value) {
                return std::unexpected("Missing recovered thermodynamic states");
            }
            material = output.value;
        } else if constexpr (std::same_as<Output, FirstHalfThermalLedger>) {
            if (!output.value) {
                return std::unexpected("Missing first-half thermal evolution energy ledger");
            }
            firstHalfThermalLedger = output.value;
            refreshCombinedThermalLedger();
        } else if constexpr (std::same_as<Output, SecondHalfThermalLedger>) {
            if (!output.value) {
                return std::unexpected("Missing second-half thermal evolution energy ledger");
            }
            secondHalfThermalLedger = output.value;
            refreshCombinedThermalLedger();
        } else if constexpr (std::same_as<Output, ComputedRadialLedger>) {
            if (!output.value) {
                return std::unexpected("Missing radial mechanics ledger");
            }
            radialLedger = output.value;
        } else if constexpr (std::same_as<Output, ComputedTectonicsLedger>) {
            if (!output.value) {
                return std::unexpected("Missing convection and tectonics ledger");
            }
            tectonicsLedger = output.value;
        } else if constexpr (std::same_as<Output, ComputedTectonicSurfaceState>) {
            if (!output.value) {
                return std::unexpected("Missing tectonic surface diagnostics state");
            }
            tectonicSurface = output.value;
        } else if constexpr (std::same_as<Output, ComputedMorphologyMemory>) {
            if (!output.value) {
                return std::unexpected("Missing persistent planetary morphology memory");
            }
            morphologyMemory = output.value;
            candidate.continuation.morphologyMemory = output.value;
        } else if constexpr (std::same_as<Output, ComputedCrustalSurface>) {
            if (!output.value) {
                return std::unexpected("Missing authoritative 2D crustal surface state");
            }
            crustalSurface = output.value;
            candidate.continuation.crustalSurface = output.value;
        } else if constexpr (std::same_as<Output, ComputedSurfaceFlowLedger>) {
            if (!output.value) {
                return std::unexpected("Missing surface-flow ledger");
            }
            surfaceFlowLedger = output.value;
        }
        return {};
    }
};
} // namespace derivean::engine::planetRun
