// Cohesive Pass DAG validator (Kahn topological sort, cycle check, mandatory Equilibration enforcement) and canonical planet/surface graphs (262 lines).
#include "pipeline/fn/CompileSimulationGraph.hpp"

#include <algorithm>
#include <array>
#include <queue>

namespace derivean::simulation::pipeline {

CompiledSimulationGraph compileSimulationGraph(
    std::span<const SimulationPassSpecification> passSpecifications,
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    CompiledSimulationGraph graph{};
    const std::size_t passCount = passSpecifications.size();
    if (passCount == 0U) {
        graph.errorMessage = "Simulation pass graph cannot be empty.";
        return graph;
    }

    auto findIndex = [&](std::string_view identifier) -> int {
        for (std::size_t index = 0U; index < passCount; ++index) {
            if (passSpecifications[index].identifier == identifier) {
                return static_cast<int>(index);
            }
        }
        return -1;
    };

    // 1. Validate unique identifiers, equilibration rules, and disabled ablation requests.
    std::vector<std::uint8_t> enabledByInputIndex(passCount, 1U);
    for (std::size_t index = 0U; index < passCount; ++index) {
        const auto& spec = passSpecifications[index];
        if (spec.identifier.empty()) {
            graph.errorMessage = "Simulation pass identifier cannot be empty.";
            return graph;
        }
        if (findIndex(spec.identifier) != static_cast<int>(index)) {
            graph.errorMessage = "Duplicate simulation pass identifier: " + std::string(spec.identifier);
            return graph;
        }
        if (spec.clearsEquilibrationFields != SimulationFieldMask::None &&
            spec.kind != SimulationPassKind::Equilibration) {
            graph.errorMessage =
                "Only Equilibration passes may clear dirty fields: " + std::string(spec.identifier);
            return graph;
        }
    }

    for (const std::string_view disabledIdentifier : disabledProcessIdentifiers) {
        const int targetIndex = findIndex(disabledIdentifier);
        if (targetIndex < 0) {
            graph.errorMessage = "Unknown disabled process identifier: " + std::string(disabledIdentifier);
            return graph;
        }
        if (passSpecifications[static_cast<std::size_t>(targetIndex)].kind != SimulationPassKind::Process) {
            graph.errorMessage =
                "Cannot disable mandatory Equilibration or Boundary pass: " + std::string(disabledIdentifier);
            return graph;
        }
        enabledByInputIndex[static_cast<std::size_t>(targetIndex)] = 0U;
    }

    // 2. Build dependency edges and run deterministic Kahn topological sort (catches cycles).
    std::vector<std::vector<std::size_t>> dependents(passCount);
    std::vector<std::size_t> inDegree(passCount, 0U);
    for (std::size_t index = 0U; index < passCount; ++index) {
        for (const std::string_view dependencyId : passSpecifications[index].afterPassIdentifiers) {
            if (dependencyId.empty()) {
                continue;
            }
            const int dependencyIndex = findIndex(dependencyId);
            if (dependencyIndex < 0) {
                graph.errorMessage =
                    "Unknown dependency '" + std::string(dependencyId) + "' in pass '" +
                    std::string(passSpecifications[index].identifier) + "'.";
                return graph;
            }
            dependents[static_cast<std::size_t>(dependencyIndex)].push_back(index);
            inDegree[index] += 1U;
        }
    }

    // Min-heap by declaration index preserves canonical declaration order for independent passes.
    std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<std::size_t>> readyQueue;
    for (std::size_t index = 0U; index < passCount; ++index) {
        if (inDegree[index] == 0U) {
            readyQueue.push(index);
        }
    }

    graph.orderedPasses.reserve(passCount);
    graph.enabledFlags.reserve(passCount);
    while (!readyQueue.empty()) {
        const std::size_t currentIndex = readyQueue.top();
        readyQueue.pop();
        graph.orderedPasses.push_back(passSpecifications[currentIndex]);
        graph.enabledFlags.push_back(enabledByInputIndex[currentIndex]);
        for (const std::size_t dependentIndex : dependents[currentIndex]) {
            inDegree[dependentIndex] -= 1U;
            if (inDegree[dependentIndex] == 0U) {
                readyQueue.push(dependentIndex);
            }
        }
    }

    if (graph.orderedPasses.size() != passCount) {
        graph.errorMessage = "Cycle detected in simulation pass DAG.";
        return graph;
    }

    // 3. Verify equilibration dirty-field invariant across the ordered execution trace:
    //    any pass that dirties TotalEnthalpy (or another equilibrated field) must be followed by an
    //    enabled Equilibration pass clearing that bit before downstream passes read derived phase/temperature
    //    and before the step concludes.
    SimulationFieldMask dirtyEquilibration = SimulationFieldMask::None;
    for (std::size_t index = 0U; index < passCount; ++index) {
        if (graph.enabledFlags[index] == 0U) {
            continue;
        }
        const auto& spec = graph.orderedPasses[index];
        const bool readsDerivedThermodynamics =
            hasSimulationField(spec.reads, SimulationFieldMask::Temperature) ||
            hasSimulationField(spec.reads, SimulationFieldMask::SolidFraction) ||
            hasSimulationField(spec.reads, SimulationFieldMask::MaterialPhase);
        if (spec.kind != SimulationPassKind::Equilibration &&
            readsDerivedThermodynamics &&
            hasSimulationField(dirtyEquilibration, SimulationFieldMask::TotalEnthalpy)) {
            graph.errorMessage =
                "Pass '" + std::string(spec.identifier) +
                "' reads derived Temperature/SolidFraction/MaterialPhase while TotalEnthalpy equilibration is dirty.";
            return graph;
        }
        dirtyEquilibration = dirtyEquilibration | spec.dirtiesEquilibrationFields;
        dirtyEquilibration = dirtyEquilibration & (~spec.clearsEquilibrationFields);
    }

    if (dirtyEquilibration != SimulationFieldMask::None) {
        graph.errorMessage =
            "Simulation pass DAG terminates with unequilibrated dirty fields (missing mandatory Equilibration pass).";
        return graph;
    }

    graph.isValid = true;
    return graph;
}

CompiledSimulationGraph buildCanonicalPlanetStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    using F = SimulationFieldMask;
    using K = SimulationPassKind;
    constexpr std::array<SimulationPassSpecification, 6> passes = {{
        {
            "planet_edge_flux", K::Process,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy | F::SolidFraction | F::BedrockElevation,
            F::None,
            {}, F::None, F::None,
        },
        {
            "planet_continuum_advection", K::Process,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy,
            {"planet_edge_flux"}, F::TotalEnthalpy, F::None,
        },
        {
            "planet_radiative_cooling", K::Process,
            F::FluidDepth | F::TotalEnthalpy | F::RadiativeBudget,
            F::TotalEnthalpy | F::RadiativeBudget,
            {"planet_continuum_advection"}, F::TotalEnthalpy, F::None,
        },
        {
            "planet_interior_geothermal", K::Process,
            F::FluidDepth | F::TotalEnthalpy | F::MantleThermalReservoir | F::CrustThickness,
            F::TotalEnthalpy | F::MantleThermalReservoir | F::CrustThickness,
            {"planet_radiative_cooling"}, F::TotalEnthalpy, F::None,
        },
        {
            "planet_thermodynamic_equilibration", K::Equilibration,
            F::FluidDepth | F::TotalEnthalpy,
            F::Temperature | F::SolidFraction | F::MaterialPhase,
            {"planet_interior_geothermal"}, F::None, F::TotalEnthalpy,
        },
        {
            "planet_rheology_drag", K::Process,
            F::FluidDepth | F::Momentum | F::Temperature | F::SolidFraction | F::MaterialPhase,
            F::Momentum,
            {"planet_thermodynamic_equilibration"}, F::None, F::None,
        },
    }};
    return compileSimulationGraph(passes, disabledProcessIdentifiers);
}

CompiledSimulationGraph buildCanonicalRadiativeJumpGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    using F = SimulationFieldMask;
    using K = SimulationPassKind;
    constexpr std::array<SimulationPassSpecification, 3> passes = {{
        {
            "radiative_cooling_jump", K::Process,
            F::FluidDepth | F::TotalEnthalpy | F::RadiativeBudget,
            F::TotalEnthalpy | F::RadiativeBudget | F::SimulationClock,
            {}, F::TotalEnthalpy, F::None,
        },
        {
            "planet_interior_geothermal", K::Process,
            F::FluidDepth | F::TotalEnthalpy | F::MantleThermalReservoir | F::CrustThickness,
            F::TotalEnthalpy | F::MantleThermalReservoir | F::CrustThickness,
            {"radiative_cooling_jump"}, F::TotalEnthalpy, F::None,
        },
        {
            "thermodynamic_phase_equilibration", K::Equilibration,
            F::FluidDepth | F::TotalEnthalpy,
            F::Temperature | F::SolidFraction | F::MaterialPhase,
            {"planet_interior_geothermal"}, F::None, F::TotalEnthalpy,
        },
    }};
    return compileSimulationGraph(passes, disabledProcessIdentifiers);
}

CompiledSimulationGraph buildCanonicalSurfaceStepGraph(
    std::span<const std::string_view> disabledProcessIdentifiers
) {
    using F = SimulationFieldMask;
    using K = SimulationPassKind;
    constexpr std::array<SimulationPassSpecification, 5> passes = {{
        {
            "surface_continuum_step", K::Process,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy | F::SolidFraction | F::BedrockElevation,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy,
            {}, F::TotalEnthalpy, F::None,
        },
        {
            "surface_thermodynamic_equilibration", K::Equilibration,
            F::FluidDepth | F::TotalEnthalpy,
            F::Temperature | F::SolidFraction | F::MaterialPhase,
            {"surface_continuum_step"}, F::None, F::TotalEnthalpy,
        },
        {
            "surface_two_way_coupling", K::Boundary,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy | F::Temperature,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy | F::Temperature | F::SolidFraction | F::MaterialPhase,
            {"surface_thermodynamic_equilibration"}, F::None, F::None,
        },
        {
            "surface_coupling_reflux", K::Equilibration,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy | F::BoundaryLedger,
            F::FluidDepth | F::Momentum | F::TotalEnthalpy | F::Temperature | F::SolidFraction | F::MaterialPhase | F::BoundaryLedger,
            {"surface_two_way_coupling"}, F::None, F::TotalEnthalpy,
        },
        {
            "surface_radiative_cooling_and_equilibration", K::Equilibration,
            F::FluidDepth | F::TotalEnthalpy | F::RadiativeBudget,
            F::TotalEnthalpy | F::Temperature | F::SolidFraction | F::MaterialPhase | F::RadiativeBudget,
            {"surface_coupling_reflux"}, F::None, F::TotalEnthalpy,
        },
    }};
    return compileSimulationGraph(passes, disabledProcessIdentifiers);
}

} // namespace derivean::simulation::pipeline
