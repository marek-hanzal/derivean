#pragma once

#include "calculation-quantities/schema/CalculationContext.hpp"
#include "calculation-quantities/schema/CalculationDecision.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/schema/PhysicsStage.hpp"
#include "planet-run/schema/PlanetGraphFields.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "radial-mechanics/schema/RadialMechanicsLedger.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermal-evolution/schema/ThermalEnergyLedger.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <memory>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::engine::planetRun {

[[nodiscard]] inline simulation::graph::CalculationDecision rejectPlanetStep(std::string reason) {
    return {simulation::graph::CalculationAction::reject, {}, std::move(reason)};
}

// Exact rational interval bisection for symmetric second-order Strang (1968) operator splitting around tectonics &
// surface flow, preceded by fast radial buoyancy settling / hydrostatic relaxation so Year-0 core iron settling
// (tau ~ 0.3 yr) executes while the magma ocean is molten before thermal cooling radiates the magma ocean to lock-up:
// Radial(dt) -> Thermal(dt/2) -> ConvectionAndTectonics(dt) -> SurfaceFlow(dt) -> Thermal(dt/2).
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

[[nodiscard]] inline simulation::thermalEvolution::ThermalEnergyLedger makeZeroThermalEnergyLedger(
    const world::MaterialFields& fields) noexcept {
    world::CompensatedSum totalEnergySum{};
    for (const double energy : fields.internalEnergyJoules) {
        world::accumulate(totalEnergySum, energy);
    }
    const double totalEnergy = world::combined(totalEnergySum);
    return simulation::thermalEvolution::ThermalEnergyLedger{
        .initialTotalInternalEnergyJoules = totalEnergy,
        .finalTotalInternalEnergyJoules = totalEnergy,
    };
}

[[nodiscard]] inline std::expected<simulation::thermalEvolution::ThermalStepResult, std::string>
evolveGatedPlanetThermalState(simulation::planetInitialization::PhysicsStage physicsStage,
                              const world::MaterialFields& stateFields,
                              const std::vector<simulation::thermodynamics::ThermodynamicState>& states,
                              const simulation::time::PhysicalInterval& interval, std::stop_token token,
                              core::WorkQueue* queue) {
    if (!simulation::planetInitialization::isThermalEvolutionEnabled(physicsStage)) {
        return simulation::thermalEvolution::ThermalStepResult{
            .fields = stateFields,
            .states = states,
            .ledger = makeZeroThermalEnergyLedger(stateFields),
        };
    }
    auto thermalConfiguration = simulation::thermalEvolution::makeDefaultThermalStepConfiguration();
    thermalConfiguration.enableMagmaOceanConvectiveTransport =
        simulation::planetInitialization::isMantleConvectionEnabled(physicsStage);
    return simulation::thermalEvolution::evolveThermalState(stateFields, states, interval,
                                                            simulation::thermodynamics::defaultComponentLaws(),
                                                            thermalConfiguration, std::move(token), queue);
}

[[nodiscard]] inline std::tuple<RadialFields, RadialMaterial, ComputedRadialLedger, RadialMechanicsDecision>
evolvePlanetRadialMechanics(const CommittedFields& fields, const CommittedMaterial& initialMaterial,
                            const StepContext& context, const StepCancellation& cancellation) {
    const auto physicsStage = context.value.physicsStage;
    return runPlanetEvolutionStage<RadialFields, RadialMaterial, ComputedRadialLedger, RadialMechanicsDecision>(
        fields, initialMaterial, context.value.physicalInterval, context.value.workQueue, cancellation,
        "Missing committed material fields or thermodynamic states", false,
        [physicsStage](
            const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
            core::WorkQueue* queue) -> std::expected<simulation::radialMechanics::RadialMechanicsResult, std::string> {
            if (!simulation::planetInitialization::isThermalEvolutionEnabled(physicsStage)) {
                return simulation::radialMechanics::RadialMechanicsResult{
                    .fields = stateFields,
                    .states = states,
                    .ledger = {},
                };
            }
            auto radialConfiguration = simulation::radialMechanics::makeDefaultRadialMechanicsConfiguration();
            radialConfiguration.enableBuoyancySettling =
                simulation::planetInitialization::isMantleConvectionEnabled(physicsStage);
            radialConfiguration.enableTidalPotential =
                simulation::planetInitialization::isThermalEvolutionEnabled(physicsStage);
            radialConfiguration.enableHydrostaticEquilibrium = true;
            return simulation::radialMechanics::evolveRadialMechanics(
                stateFields, states, interval, simulation::thermodynamics::defaultComponentLaws(), radialConfiguration,
                token, queue);
        });
}

[[nodiscard]] inline std::tuple<FirstHalfThermalFields, FirstHalfThermalMaterial, FirstHalfThermalLedger,
                                FirstHalfThermalDecision>
evolvePlanetThermalStateFirstHalf(const RadialFields& fields, const RadialMaterial& radialMaterial,
                                  const StepContext& context, const StepCancellation& cancellation) {
    const auto [firstHalfInterval, secondHalfInterval] = splitPhysicalIntervalForStrang(context.value.physicalInterval);
    (void)secondHalfInterval;
    const auto physicsStage = context.value.physicsStage;
    return runPlanetEvolutionStage<FirstHalfThermalFields, FirstHalfThermalMaterial, FirstHalfThermalLedger,
                                   FirstHalfThermalDecision>(
        fields, radialMaterial, firstHalfInterval, context.value.workQueue, cancellation,
        "Missing radial material fields or thermodynamic states", false,
        [physicsStage](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
                       core::WorkQueue* queue) {
            return evolveGatedPlanetThermalState(physicsStage, stateFields, states, interval, std::move(token), queue);
        });
}

[[nodiscard]] inline std::tuple<ConvectionFields, ConvectionMaterial, ComputedTectonicsLedger,
                                ComputedTectonicSurfaceState, ComputedMorphologyMemory, ComputedCrustalSurface,
                                ConvectionTectonicsDecision>
evolvePlanetConvectionAndTectonics(const FirstHalfThermalFields& fields,
                                   const FirstHalfThermalMaterial& thermalMaterial,
                                   const CommittedMorphologyMemory& priorMorphology,
                                   const CommittedCrustalSurface& priorCrustalSurface, const StepContext& context,
                                   const StepCancellation& cancellation) {
    if (cancellation.value.stop_requested()) {
        return {{}, {}, {}, {}, {}, {}, {rejectPlanetStep("Planet calculation cancelled")}};
    }
    if (!fields.value || !thermalMaterial.value) {
        return {{}, {}, {}, {}, {}, {}, {rejectPlanetStep("Missing first-half thermal material fields or states")}};
    }
    auto tectonicsConfiguration = simulation::crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    tectonicsConfiguration.physicsStage = context.value.physicsStage;
    auto evolved = simulation::crustalTectonics::evolveConvectionAndTectonics(
        *fields.value, *thermalMaterial.value, context.value.physicalInterval,
        simulation::thermodynamics::defaultComponentLaws(), tectonicsConfiguration, cancellation.value,
        context.value.workQueue, priorMorphology.value.get(), priorCrustalSurface.value.get(),
        context.value.historyLedger, context.value.historyRunIdentifier, context.value.historyPublishSequence);
    if (!evolved) {
        return {{}, {}, {}, {}, {}, {}, {rejectPlanetStep(std::move(evolved.error()))}};
    }
    evolved->surfaceState.revision = fields.value->revision + 1U;
    evolved->morphologyMemory.revision = fields.value->revision + 1U;
    evolved->crustalSurface.revision = fields.value->revision + 1U;
    return {
        {std::make_shared<const world::MaterialFields>(std::move(evolved->fields))},
        {std::make_shared<const std::vector<simulation::thermodynamics::ThermodynamicState>>(
            std::move(evolved->states))},
        {std::make_shared<const simulation::crustalTectonics::TectonicsLedger>(evolved->ledger)},
        {std::make_shared<const simulation::crustalTectonics::TectonicSurfaceState>(std::move(evolved->surfaceState))},
        {std::make_shared<const simulation::crustalTectonics::PlanetaryMorphologyMemory>(
            std::move(evolved->morphologyMemory))},
        {std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(std::move(evolved->crustalSurface))},
        {{simulation::graph::CalculationAction::accept}},
    };
}

[[nodiscard]] inline std::tuple<SurfaceFlowFields, SurfaceFlowMaterial, ComputedSurfaceFlowLedger, SurfaceFlowDecision>
evolvePlanetSurfaceFlow(const ConvectionFields& fields, const ConvectionMaterial& convectionMaterial,
                        const StepContext& context, const StepCancellation& cancellation) {
    const auto physicsStage = context.value.physicsStage;
    return runPlanetEvolutionStage<SurfaceFlowFields, SurfaceFlowMaterial, ComputedSurfaceFlowLedger,
                                   SurfaceFlowDecision>(
        fields, convectionMaterial, context.value.physicalInterval, context.value.workQueue, cancellation,
        "Missing convection material fields or thermodynamic states", false,
        [physicsStage](
            const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
            core::WorkQueue* queue) -> std::expected<simulation::surfaceFlow::PlanetSurfaceFlowResult, std::string> {
            if (!simulation::planetInitialization::isPrimaryMeltEnabled(physicsStage)) {
                return simulation::surfaceFlow::PlanetSurfaceFlowResult{
                    .fields = stateFields,
                    .states = states,
                    .ledger = {},
                };
            }
            return simulation::surfaceFlow::evolvePlanetSurfaceFlow(stateFields, states, interval, token, queue);
        });
}

[[nodiscard]] inline std::tuple<EvolvedFields, RecoveredMaterial, SecondHalfThermalLedger, SecondHalfThermalDecision>
evolvePlanetThermalStateSecondHalf(const SurfaceFlowFields& fields, const SurfaceFlowMaterial& surfaceFlowMaterial,
                                   const StepContext& context, const StepCancellation& cancellation) {
    const auto [firstHalfInterval, secondHalfInterval] = splitPhysicalIntervalForStrang(context.value.physicalInterval);
    (void)firstHalfInterval;
    const auto physicsStage = context.value.physicsStage;
    return runPlanetEvolutionStage<EvolvedFields, RecoveredMaterial, SecondHalfThermalLedger,
                                   SecondHalfThermalDecision>(
        fields, surfaceFlowMaterial, secondHalfInterval, context.value.workQueue, cancellation,
        "Missing surface-flow material fields or thermodynamic states", true,
        [physicsStage](const auto& stateFields, const auto& states, const auto& interval, std::stop_token token,
                       core::WorkQueue* queue) {
            return evolveGatedPlanetThermalState(physicsStage, stateFields, states, interval, std::move(token), queue);
        });
}

// 3D Barnes-Hut gravity assembly and mechanics integration are computed once on finalized published fields
// in PlanetModel::publishStep (inner physics stages use local spherical enclosed-mass gravity directly).
using PlanetGraph = simulation::graph::Graph<
    simulation::graph::Source<CommittedFields>, simulation::graph::Source<CommittedMaterial>,
    simulation::graph::Source<CommittedMorphologyMemory>, simulation::graph::Source<CommittedCrustalSurface>,
    simulation::graph::Source<StepContext>, simulation::graph::Source<StepCancellation>,
    simulation::graph::Node<"evolvePlanetRadialMechanics", "planet", evolvePlanetRadialMechanics>,
    simulation::graph::Node<"evolvePlanetThermalStateFirstHalf", "planet", evolvePlanetThermalStateFirstHalf>,
    simulation::graph::Node<"evolvePlanetConvectionAndTectonics", "planet", evolvePlanetConvectionAndTectonics>,
    simulation::graph::Node<"evolvePlanetSurfaceFlow", "planet", evolvePlanetSurfaceFlow>,
    simulation::graph::Node<"evolvePlanetThermalStateSecondHalf", "planet", evolvePlanetThermalStateSecondHalf>>;

} // namespace derivean::engine::planetRun
