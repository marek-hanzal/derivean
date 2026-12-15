#pragma once

#include "calculation-quantities/schema/CalculationContext.hpp"
#include "calculation-quantities/schema/CalculationDecision.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"
#include "gravity/fn/Gravity.hpp"
#include "planet-run/schema/PlanetGraphFields.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "radial-mechanics/schema/RadialMechanicsLedger.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermal-evolution/schema/ThermalEnergyLedger.hpp"

#include <memory>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::planetRun {

[[nodiscard]] inline simulation::graph::CalculationDecision rejectPlanetStep(std::string reason) {
    return {simulation::graph::CalculationAction::reject, {}, std::move(reason)};
}

// Exact rational interval bisection for symmetric second-order Strang (1968) operator splitting:
// Thermal(dt/2) -> Radial(dt) -> ConvectionAndTectonics(dt) -> SurfaceFlow(dt) -> Thermal(dt/2).
[[nodiscard]] inline std::pair<simulation::time::PhysicalInterval, simulation::time::PhysicalInterval>
splitPhysicalIntervalForStrang(const simulation::time::PhysicalInterval& interval) noexcept {
    const simulation::time::ExactSeconds firstHalfDuration = interval.durationSeconds / 2U;
    const simulation::time::ExactSeconds secondHalfDuration = interval.durationSeconds - firstHalfDuration;
    return {
        simulation::time::PhysicalInterval{interval.beginSeconds, firstHalfDuration},
        simulation::time::PhysicalInterval{interval.beginSeconds + firstHalfDuration, secondHalfDuration},
    };
}

template <typename OutputFields, typename OutputMaterial, typename OutputLedger, typename OutputDecision,
          typename InputFields, typename InputMaterial, typename EvolutionFunction>
[[nodiscard]] inline std::tuple<OutputFields, OutputMaterial, OutputLedger, OutputDecision> runPlanetEvolutionStage(
    const InputFields& fields, const InputMaterial& material, const simulation::time::PhysicalInterval& interval,
    core::WorkQueue* workQueue, const StepCancellation& cancellation, const char* missingInputsMessage,
    bool incrementRevision, EvolutionFunction&& evolve) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !material.value) {
        return {{}, {}, {}, {rejectPlanetStep(missingInputsMessage)}};
    }
    auto evolved = evolve(*fields.value, *material.value, interval, cancellation.value, workQueue);
    if (!evolved) {
        return {{}, {}, {}, {rejectPlanetStep(std::move(evolved.error()))}};
    }
    if (incrementRevision) {
        evolved->fields.revision = fields.value->revision + 1U;
    }
    return {
        {std::make_shared<const world::MaterialFields>(std::move(evolved->fields))},
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(
            std::move(evolved->states))},
        {std::make_shared<const std::decay_t<decltype(evolved->ledger)>>(evolved->ledger)},
        {{simulation::graph::CalculationAction::accept}},
    };
}

[[nodiscard]] inline std::tuple<FirstHalfThermalFields, FirstHalfThermalMaterial, FirstHalfThermalLedger,
                                FirstHalfThermalDecision>
evolvePlanetThermalStateFirstHalf(const CommittedFields& fields, const CommittedMaterial& initialMaterial,
                                  const StepContext& context, const StepCancellation& cancellation) {
    const auto [firstHalfInterval, secondHalfInterval] = splitPhysicalIntervalForStrang(context.value.physicalInterval);
    (void)secondHalfInterval;
    return runPlanetEvolutionStage<FirstHalfThermalFields, FirstHalfThermalMaterial, FirstHalfThermalLedger,
                                   FirstHalfThermalDecision>(
        fields, initialMaterial, firstHalfInterval, context.value.workQueue, cancellation,
        "Missing committed material fields or thermodynamic states", false,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::thermalEvolution::evolveThermalState(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<RadialFields, RadialMaterial, ComputedRadialLedger, RadialMechanicsDecision>
evolvePlanetRadialMechanics(const FirstHalfThermalFields& fields, const FirstHalfThermalMaterial& thermalMaterial,
                            const StepContext& context, const StepCancellation& cancellation) {
    return runPlanetEvolutionStage<RadialFields, RadialMaterial, ComputedRadialLedger, RadialMechanicsDecision>(
        fields, thermalMaterial, context.value.physicalInterval, context.value.workQueue, cancellation,
        "Missing first-half thermal material fields or thermodynamic states", false,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::radialMechanics::evolveRadialMechanics(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<ConvectionFields, ConvectionMaterial, ComputedTectonicsLedger,
                                ComputedTectonicSurfaceState, ComputedMorphologyMemory, ConvectionTectonicsDecision>
evolvePlanetConvectionAndTectonics(const RadialFields& fields, const RadialMaterial& radialMaterial,
                                   const CommittedMorphologyMemory& priorMorphology, const StepContext& context,
                                   const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !radialMaterial.value) {
        return {{}, {}, {}, {}, {}, {rejectPlanetStep("Missing radial material fields or thermodynamic states")}};
    }
    auto evolved = simulation::crustalTectonics::evolveConvectionAndTectonics(
        *fields.value, *radialMaterial.value, context.value.physicalInterval, cancellation.value,
        context.value.workQueue, priorMorphology.value.get());
    if (!evolved) {
        return {{}, {}, {}, {}, {}, {rejectPlanetStep(std::move(evolved.error()))}};
    }
    evolved->surfaceState.revision = fields.value->revision + 1U;
    evolved->morphologyMemory.revision = fields.value->revision + 1U;
    return {
        {std::make_shared<const world::MaterialFields>(std::move(evolved->fields))},
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(
            std::move(evolved->states))},
        {std::make_shared<const simulation::crustalTectonics::TectonicsLedger>(evolved->ledger)},
        {std::make_shared<const simulation::crustalTectonics::TectonicSurfaceState>(std::move(evolved->surfaceState))},
        {std::make_shared<const simulation::crustalTectonics::PlanetaryMorphologyMemory>(
            std::move(evolved->morphologyMemory))},
        {{simulation::graph::CalculationAction::accept}},
    };
}

[[nodiscard]] inline std::tuple<SurfaceFlowFields, SurfaceFlowMaterial, ComputedSurfaceFlowLedger, SurfaceFlowDecision>
evolvePlanetSurfaceFlow(const ConvectionFields& fields, const ConvectionMaterial& convectionMaterial,
                        const StepContext& context, const StepCancellation& cancellation) {
    return runPlanetEvolutionStage<SurfaceFlowFields, SurfaceFlowMaterial, ComputedSurfaceFlowLedger,
                                   SurfaceFlowDecision>(
        fields, convectionMaterial, context.value.physicalInterval, context.value.workQueue, cancellation,
        "Missing convection material fields or thermodynamic states", false,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::surfaceFlow::evolvePlanetSurfaceFlow(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<EvolvedFields, RecoveredMaterial, SecondHalfThermalLedger, SecondHalfThermalDecision>
evolvePlanetThermalStateSecondHalf(const SurfaceFlowFields& fields, const SurfaceFlowMaterial& surfaceFlowMaterial,
                                   const StepContext& context, const StepCancellation& cancellation) {
    const auto [firstHalfInterval, secondHalfInterval] = splitPhysicalIntervalForStrang(context.value.physicalInterval);
    (void)firstHalfInterval;
    return runPlanetEvolutionStage<EvolvedFields, RecoveredMaterial, SecondHalfThermalLedger,
                                   SecondHalfThermalDecision>(
        fields, surfaceFlowMaterial, secondHalfInterval, context.value.workQueue, cancellation,
        "Missing surface-flow material fields or thermodynamic states", true,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::thermalEvolution::evolveThermalState(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<WorkingGravityField, GravityAssemblyDecision> assemblePlanetGravity(
    const EvolvedFields& fields) {
    if (!fields.value) {
        return {{}, {rejectPlanetStep("Missing evolved material fields")}};
    }
    auto assembled = simulation::gravity::assembleGravityField(fields.value);
    if (!assembled) {
        return {{}, {rejectPlanetStep(std::move(assembled.error()))}};
    }
    return {{std::move(*assembled)}, {{simulation::graph::CalculationAction::accept}}};
}

[[nodiscard]] inline std::tuple<ComputedGravityMechanics, GravityMechanicsDecision> integratePlanetGravity(
    const WorkingGravityField& field, const StepContext& context, const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!field.value) {
        return {{}, {rejectPlanetStep("Missing working gravity field")}};
    }
    auto mechanics =
        simulation::gravity::gravityMechanicsWithDiagnostics(field.value, cancellation.value, context.value.workQueue);
    if (!mechanics) {
        return {{}, {rejectPlanetStep(std::move(mechanics.error().reason))}};
    }
    return {{std::make_shared<const simulation::gravity::GravityMechanics>(std::move(*mechanics))},
            {{simulation::graph::CalculationAction::accept}}};
}

using PlanetGraph = simulation::graph::Graph<
    simulation::graph::Source<CommittedFields>, simulation::graph::Source<CommittedMaterial>,
    simulation::graph::Source<CommittedMorphologyMemory>, simulation::graph::Source<StepContext>,
    simulation::graph::Source<StepCancellation>,
    simulation::graph::Node<"evolvePlanetThermalStateFirstHalf", "planet", evolvePlanetThermalStateFirstHalf>,
    simulation::graph::Node<"evolvePlanetRadialMechanics", "planet", evolvePlanetRadialMechanics>,
    simulation::graph::Node<"evolvePlanetConvectionAndTectonics", "planet", evolvePlanetConvectionAndTectonics>,
    simulation::graph::Node<"evolvePlanetSurfaceFlow", "planet", evolvePlanetSurfaceFlow>,
    simulation::graph::Node<"evolvePlanetThermalStateSecondHalf", "planet", evolvePlanetThermalStateSecondHalf>,
    simulation::graph::Node<"assemblePlanetGravity", "planet", assemblePlanetGravity>,
    simulation::graph::Node<"integratePlanetGravity", "planet", integratePlanetGravity>>;

} // namespace derivean::engine::planetRun
