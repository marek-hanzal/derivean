#pragma once

#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include "calculation-quantities/schema/CalculationContext.hpp"
#include "calculation-quantities/schema/CalculationDecision.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"
#include "gravity/fn/Gravity.hpp"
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

using CommittedFields =
    simulation::graph::Field<"committedFields", simulation::graph::Quantity::materialFields,
                             simulation::graph::Scope::region, simulation::graph::Origin::committed>;
using CommittedMaterial =
    simulation::graph::Field<"committedMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region, simulation::graph::Origin::committed>;
using StepContext = simulation::graph::Field<"stepContext", simulation::graph::Quantity::context,
                                             simulation::graph::Scope::interval, simulation::graph::Origin::committed>;
using StepCancellation =
    simulation::graph::Field<"stepCancellation", simulation::graph::Quantity::cancellation,
                             simulation::graph::Scope::interval, simulation::graph::Origin::committed>;

using ThermalFields = simulation::graph::Field<"thermalFields", simulation::graph::Quantity::materialFields,
                                               simulation::graph::Scope::region>;
using ThermalMaterial = simulation::graph::Field<"thermalMaterial", simulation::graph::Quantity::thermodynamicStates,
                                                 simulation::graph::Scope::region>;
using ComputedThermalLedger =
    simulation::graph::Field<"computedThermalLedger", simulation::graph::Quantity::thermalLedger,
                             simulation::graph::Scope::interval>;
using ThermalEvolutionDecision =
    simulation::graph::Field<"thermalEvolutionDecision", simulation::graph::Quantity::decision,
                             simulation::graph::Scope::interval>;

using RadialFields = simulation::graph::Field<"radialFields", simulation::graph::Quantity::materialFields,
                                              simulation::graph::Scope::region>;
using RadialMaterial = simulation::graph::Field<"radialMaterial", simulation::graph::Quantity::thermodynamicStates,
                                                simulation::graph::Scope::region>;
using ComputedRadialLedger = simulation::graph::Field<"computedRadialLedger", simulation::graph::Quantity::radialLedger,
                                                      simulation::graph::Scope::interval>;
using RadialMechanicsDecision =
    simulation::graph::Field<"radialMechanicsDecision", simulation::graph::Quantity::decision,
                             simulation::graph::Scope::interval>;

using ConvectionFields = simulation::graph::Field<"convectionFields", simulation::graph::Quantity::materialFields,
                                                  simulation::graph::Scope::region>;
using ConvectionMaterial =
    simulation::graph::Field<"convectionMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using ComputedTectonicsLedger =
    simulation::graph::Field<"computedTectonicsLedger", simulation::graph::Quantity::tectonicsLedger,
                             simulation::graph::Scope::interval>;
using ComputedTectonicSurfaceState =
    simulation::graph::Field<"computedTectonicSurfaceState", simulation::graph::Quantity::tectonicSurfaceState,
                             simulation::graph::Scope::region>;
using ConvectionTectonicsDecision =
    simulation::graph::Field<"convectionTectonicsDecision", simulation::graph::Quantity::decision,
                             simulation::graph::Scope::interval>;

using EvolvedFields = simulation::graph::Field<"evolvedFields", simulation::graph::Quantity::materialFields,
                                               simulation::graph::Scope::region>;
using RecoveredMaterial =
    simulation::graph::Field<"recoveredMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using ComputedSurfaceFlowLedger =
    simulation::graph::Field<"computedSurfaceFlowLedger", simulation::graph::Quantity::surfaceFlowLedger,
                             simulation::graph::Scope::interval>;
using SurfaceFlowDecision = simulation::graph::Field<"surfaceFlowDecision", simulation::graph::Quantity::decision,
                                                     simulation::graph::Scope::interval>;

using WorkingGravityField = simulation::graph::Field<"workingGravityField", simulation::graph::Quantity::gravityField,
                                                     simulation::graph::Scope::region>;
using GravityAssemblyDecision =
    simulation::graph::Field<"gravityAssemblyDecision", simulation::graph::Quantity::decision,
                             simulation::graph::Scope::interval>;
using ComputedGravityMechanics =
    simulation::graph::Field<"computedGravityMechanics", simulation::graph::Quantity::gravityMechanics,
                             simulation::graph::Scope::region>;
using GravityMechanicsDecision =
    simulation::graph::Field<"gravityMechanicsDecision", simulation::graph::Quantity::decision,
                             simulation::graph::Scope::interval>;

[[nodiscard]] inline simulation::graph::CalculationDecision rejectPlanetStep(std::string reason) {
    return {simulation::graph::CalculationAction::reject, {}, std::move(reason)};
}

template <typename OutputFields, typename OutputMaterial, typename OutputLedger, typename OutputDecision,
          typename InputFields, typename InputMaterial, typename EvolutionFunction>
[[nodiscard]] inline std::tuple<OutputFields, OutputMaterial, OutputLedger, OutputDecision> runPlanetEvolutionStage(
    const InputFields& fields, const InputMaterial& material, const StepContext& context,
    const StepCancellation& cancellation, const char* missingInputsMessage, bool incrementRevision,
    EvolutionFunction&& evolve) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !material.value) {
        return {{}, {}, {}, {rejectPlanetStep(missingInputsMessage)}};
    }
    auto evolved = evolve(*fields.value, *material.value, context.value.physicalInterval, cancellation.value,
                          context.value.workQueue);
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

[[nodiscard]] inline std::tuple<ThermalFields, ThermalMaterial, ComputedThermalLedger, ThermalEvolutionDecision>
evolvePlanetThermalState(const CommittedFields& fields, const CommittedMaterial& initialMaterial,
                         const StepContext& context, const StepCancellation& cancellation) {
    return runPlanetEvolutionStage<ThermalFields, ThermalMaterial, ComputedThermalLedger, ThermalEvolutionDecision>(
        fields, initialMaterial, context, cancellation, "Missing committed material fields or thermodynamic states",
        false,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::thermalEvolution::evolveThermalState(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<RadialFields, RadialMaterial, ComputedRadialLedger, RadialMechanicsDecision>
evolvePlanetRadialMechanics(const ThermalFields& fields, const ThermalMaterial& thermalMaterial,
                            const StepContext& context, const StepCancellation& cancellation) {
    return runPlanetEvolutionStage<RadialFields, RadialMaterial, ComputedRadialLedger, RadialMechanicsDecision>(
        fields, thermalMaterial, context, cancellation, "Missing thermal material fields or thermodynamic states",
        false,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::radialMechanics::evolveRadialMechanics(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<ConvectionFields, ConvectionMaterial, ComputedTectonicsLedger,
                                ComputedTectonicSurfaceState, ConvectionTectonicsDecision>
evolvePlanetConvectionAndTectonics(const RadialFields& fields, const RadialMaterial& radialMaterial,
                                   const StepContext& context, const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !radialMaterial.value) {
        return {{}, {}, {}, {}, {rejectPlanetStep("Missing radial material fields or thermodynamic states")}};
    }
    auto evolved = simulation::crustalTectonics::evolveConvectionAndTectonics(
        *fields.value, *radialMaterial.value, context.value.physicalInterval, cancellation.value,
        context.value.workQueue);
    if (!evolved) {
        return {{}, {}, {}, {}, {rejectPlanetStep(std::move(evolved.error()))}};
    }
    evolved->surfaceState.revision = fields.value->revision + 1U;
    return {
        {std::make_shared<const world::MaterialFields>(std::move(evolved->fields))},
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(
            std::move(evolved->states))},
        {std::make_shared<const simulation::crustalTectonics::TectonicsLedger>(evolved->ledger)},
        {std::make_shared<const simulation::crustalTectonics::TectonicSurfaceState>(std::move(evolved->surfaceState))},
        {{simulation::graph::CalculationAction::accept}},
    };
}

[[nodiscard]] inline std::tuple<EvolvedFields, RecoveredMaterial, ComputedSurfaceFlowLedger, SurfaceFlowDecision>
evolvePlanetSurfaceFlow(const ConvectionFields& fields, const ConvectionMaterial& convectionMaterial,
                        const StepContext& context, const StepCancellation& cancellation) {
    return runPlanetEvolutionStage<EvolvedFields, RecoveredMaterial, ComputedSurfaceFlowLedger, SurfaceFlowDecision>(
        fields, convectionMaterial, context, cancellation, "Missing convection material fields or thermodynamic states",
        true,
        [](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
           core::WorkQueue* queue) {
            return simulation::surfaceFlow::evolvePlanetSurfaceFlow(stateFields, states, interval, token, queue);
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
    simulation::graph::Source<StepContext>, simulation::graph::Source<StepCancellation>,
    simulation::graph::Node<"evolvePlanetThermalState", "planet", evolvePlanetThermalState>,
    simulation::graph::Node<"evolvePlanetRadialMechanics", "planet", evolvePlanetRadialMechanics>,
    simulation::graph::Node<"evolvePlanetConvectionAndTectonics", "planet", evolvePlanetConvectionAndTectonics>,
    simulation::graph::Node<"evolvePlanetSurfaceFlow", "planet", evolvePlanetSurfaceFlow>,
    simulation::graph::Node<"assemblePlanetGravity", "planet", assemblePlanetGravity>,
    simulation::graph::Node<"integratePlanetGravity", "planet", integratePlanetGravity>>;

} // namespace derivean::engine::planetRun
