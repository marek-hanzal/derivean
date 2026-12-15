#pragma once

#include "calculation-quantities/fn/PlanetaryGraph.hpp"

namespace derivean::engine::planetRun {

using CommittedFields =
    simulation::graph::Field<"committedFields", simulation::graph::Quantity::materialFields,
                             simulation::graph::Scope::region, simulation::graph::Origin::committed>;
using CommittedMaterial =
    simulation::graph::Field<"committedMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region, simulation::graph::Origin::committed>;
using CommittedMorphologyMemory =
    simulation::graph::Field<"committedMorphologyMemory", simulation::graph::Quantity::planetaryMorphologyMemory,
                             simulation::graph::Scope::region, simulation::graph::Origin::committed>;
using StepContext = simulation::graph::Field<"stepContext", simulation::graph::Quantity::context,
                                             simulation::graph::Scope::interval, simulation::graph::Origin::committed>;
using StepCancellation =
    simulation::graph::Field<"stepCancellation", simulation::graph::Quantity::cancellation,
                             simulation::graph::Scope::interval, simulation::graph::Origin::committed>;

using FirstHalfThermalFields =
    simulation::graph::Field<"firstHalfThermalFields", simulation::graph::Quantity::materialFields,
                             simulation::graph::Scope::region>;
using FirstHalfThermalMaterial =
    simulation::graph::Field<"firstHalfThermalMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using FirstHalfThermalLedger =
    simulation::graph::Field<"firstHalfThermalLedger", simulation::graph::Quantity::thermalLedger,
                             simulation::graph::Scope::interval>;
using FirstHalfThermalDecision =
    simulation::graph::Field<"firstHalfThermalDecision", simulation::graph::Quantity::decision,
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
using ComputedMorphologyMemory =
    simulation::graph::Field<"computedMorphologyMemory", simulation::graph::Quantity::planetaryMorphologyMemory,
                             simulation::graph::Scope::region>;
using ConvectionTectonicsDecision =
    simulation::graph::Field<"convectionTectonicsDecision", simulation::graph::Quantity::decision,
                             simulation::graph::Scope::interval>;

using SurfaceFlowFields = simulation::graph::Field<"surfaceFlowFields", simulation::graph::Quantity::materialFields,
                                                   simulation::graph::Scope::region>;
using SurfaceFlowMaterial =
    simulation::graph::Field<"surfaceFlowMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using ComputedSurfaceFlowLedger =
    simulation::graph::Field<"computedSurfaceFlowLedger", simulation::graph::Quantity::surfaceFlowLedger,
                             simulation::graph::Scope::interval>;
using SurfaceFlowDecision = simulation::graph::Field<"surfaceFlowDecision", simulation::graph::Quantity::decision,
                                                     simulation::graph::Scope::interval>;

using EvolvedFields = simulation::graph::Field<"evolvedFields", simulation::graph::Quantity::materialFields,
                                               simulation::graph::Scope::region>;
using RecoveredMaterial =
    simulation::graph::Field<"recoveredMaterial", simulation::graph::Quantity::thermodynamicStates,
                             simulation::graph::Scope::region>;
using SecondHalfThermalLedger =
    simulation::graph::Field<"secondHalfThermalLedger", simulation::graph::Quantity::thermalLedger,
                             simulation::graph::Scope::interval>;
using SecondHalfThermalDecision =
    simulation::graph::Field<"secondHalfThermalDecision", simulation::graph::Quantity::decision,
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

} // namespace derivean::engine::planetRun
