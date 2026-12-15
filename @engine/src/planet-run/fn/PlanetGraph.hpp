#pragma once

#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationDecision.hpp"
#include "calculation-graph/schema/Field.hpp"
#include "calculation-graph/schema/Node.hpp"
#include "calculation-graph/schema/Source.hpp"
#include "gravity/fn/Gravity.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <memory>
#include <tuple>
#include <vector>

namespace derivean::engine::planetRun {

using CommittedFields =
    simulation::graph::Field<"committedFields", simulation::graph::Quantity::materialFields,
                             simulation::graph::Scope::region, simulation::graph::Origin::committed>;
using StepCancellation =
    simulation::graph::Field<"stepCancellation", simulation::graph::Quantity::cancellation,
                             simulation::graph::Scope::interval, simulation::graph::Origin::committed>;
using RecoveredMaterial =
    simulation::graph::Field<"recoveredMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using MaterialDecision = simulation::graph::Field<"materialDecision", simulation::graph::Quantity::decision,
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

[[nodiscard]] inline std::tuple<RecoveredMaterial, MaterialDecision> recoverPlanetMaterial(
    const CommittedFields& fields, const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value) {
        return {{}, {rejectPlanetStep("Missing committed material fields")}};
    }
    auto recovered = simulation::thermodynamics::recoverMaterialStates(*fields.value);
    if (!recovered) {
        return {{}, {rejectPlanetStep(recovered.error().materialError.reason)}};
    }
    return {
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(std::move(*recovered))},
        {{simulation::graph::CalculationAction::accept}}};
}

[[nodiscard]] inline std::tuple<WorkingGravityField, GravityAssemblyDecision> assemblePlanetGravity(
    const CommittedFields& fields) {
    if (!fields.value) {
        return {{}, {rejectPlanetStep("Missing committed material fields")}};
    }
    auto assembled = simulation::gravity::assembleGravityField(fields.value);
    if (!assembled) {
        return {{}, {rejectPlanetStep(std::move(assembled.error()))}};
    }
    return {{std::move(*assembled)}, {{simulation::graph::CalculationAction::accept}}};
}

[[nodiscard]] inline std::tuple<ComputedGravityMechanics, GravityMechanicsDecision> integratePlanetGravity(
    const WorkingGravityField& field, const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!field.value) {
        return {{}, {rejectPlanetStep("Missing working gravity field")}};
    }
    auto mechanics = simulation::gravity::gravityMechanicsWithDiagnostics(field.value, cancellation.value);
    if (!mechanics) {
        return {{}, {rejectPlanetStep(std::move(mechanics.error().reason))}};
    }
    return {{std::make_shared<const simulation::gravity::GravityMechanics>(std::move(*mechanics))},
            {{simulation::graph::CalculationAction::accept}}};
}

using PlanetGraph =
    simulation::graph::Graph<simulation::graph::Source<CommittedFields>, simulation::graph::Source<StepCancellation>,
                             simulation::graph::Node<"recoverPlanetMaterial", "planet", recoverPlanetMaterial>,
                             simulation::graph::Node<"assemblePlanetGravity", "planet", assemblePlanetGravity>,
                             simulation::graph::Node<"integratePlanetGravity", "planet", integratePlanetGravity>>;

} // namespace derivean::engine::planetRun
