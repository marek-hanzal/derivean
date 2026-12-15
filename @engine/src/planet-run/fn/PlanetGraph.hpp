#pragma once

#include "calculation-quantities/fn/PlanetaryGraph.hpp"
#include "calculation-quantities/schema/CalculationContext.hpp"
#include "calculation-quantities/schema/CalculationDecision.hpp"
#include "gravity/fn/Gravity.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "radial-mechanics/schema/RadialMechanicsLedger.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermal-evolution/schema/ThermalEnergyLedger.hpp"

#include <memory>
#include <tuple>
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

using EvolvedFields = simulation::graph::Field<"evolvedFields", simulation::graph::Quantity::materialFields,
                                               simulation::graph::Scope::region>;
using RecoveredMaterial =
    simulation::graph::Field<"recoveredMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using ComputedRadialLedger = simulation::graph::Field<"computedRadialLedger", simulation::graph::Quantity::radialLedger,
                                                      simulation::graph::Scope::interval>;
using RadialMechanicsDecision =
    simulation::graph::Field<"radialMechanicsDecision", simulation::graph::Quantity::decision,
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

[[nodiscard]] inline std::tuple<ThermalFields, ThermalMaterial, ComputedThermalLedger, ThermalEvolutionDecision>
evolvePlanetThermalState(const CommittedFields& fields, const CommittedMaterial& initialMaterial,
                         const StepContext& context, const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !initialMaterial.value) {
        return {{}, {}, {}, {rejectPlanetStep("Missing committed material fields or thermodynamic states")}};
    }
    auto evolved = simulation::thermalEvolution::evolveThermalState(*fields.value, *initialMaterial.value,
                                                                    context.value.physicalInterval, cancellation.value,
                                                                    context.value.workQueue);
    if (!evolved) {
        return {{}, {}, {}, {rejectPlanetStep(std::move(evolved.error()))}};
    }
    return {
        {std::make_shared<const world::MaterialFields>(std::move(evolved->fields))},
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(
            std::move(evolved->states))},
        {std::make_shared<const simulation::thermalEvolution::ThermalEnergyLedger>(evolved->ledger)},
        {{simulation::graph::CalculationAction::accept}},
    };
}

[[nodiscard]] inline std::tuple<EvolvedFields, RecoveredMaterial, ComputedRadialLedger, RadialMechanicsDecision>
evolvePlanetRadialMechanics(const ThermalFields& fields, const ThermalMaterial& thermalMaterial,
                            const StepContext& context, const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !thermalMaterial.value) {
        return {{}, {}, {}, {rejectPlanetStep("Missing thermal material fields or thermodynamic states")}};
    }
    auto evolved = simulation::radialMechanics::evolveRadialMechanics(*fields.value, *thermalMaterial.value,
                                                                      context.value.physicalInterval,
                                                                      cancellation.value, context.value.workQueue);
    if (!evolved) {
        return {{}, {}, {}, {rejectPlanetStep(std::move(evolved.error()))}};
    }
    evolved->fields.revision = fields.value->revision + 1U;
    return {
        {std::make_shared<const world::MaterialFields>(std::move(evolved->fields))},
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(
            std::move(evolved->states))},
        {std::make_shared<const simulation::radialMechanics::RadialMechanicsLedger>(evolved->ledger)},
        {{simulation::graph::CalculationAction::accept}},
    };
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
    simulation::graph::Node<"assemblePlanetGravity", "planet", assemblePlanetGravity>,
    simulation::graph::Node<"integratePlanetGravity", "planet", integratePlanetGravity>>;

} // namespace derivean::engine::planetRun
