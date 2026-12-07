#include "pipeline/fn/CompileSimulationGraph.hpp"

#include <array>
#include <cstdint>
#include <functional>
#include <queue>
#include <vector>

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

    // 1. Validate unique identifiers, typed pass identifiers, equilibration rules, and disabled ablation requests.
    std::vector<std::uint8_t> enabledByInputIndex(passCount, 1U);
    std::uint64_t declaredPassIdentifierMask = 0ULL;
    for (std::size_t index = 0U; index < passCount; ++index) {
        const SimulationPassSpecification& passSpecification = passSpecifications[index];
        if (passSpecification.identifier.empty()) {
            graph.errorMessage = "Simulation pass identifier cannot be empty.";
            return graph;
        }
        if (findIndex(passSpecification.identifier) != static_cast<int>(index)) {
            graph.errorMessage = "Duplicate simulation pass identifier: " + std::string(passSpecification.identifier);
            return graph;
        }
        const std::uint64_t identifierBit = simulationPassIdentifierBit(passSpecification.passIdentifier);
        if (identifierBit != 0ULL) {
            if ((declaredPassIdentifierMask & identifierBit) != 0ULL) {
                graph.errorMessage =
                    "Duplicate typed simulation pass identifier: " + std::string(passSpecification.identifier);
                return graph;
            }
            declaredPassIdentifierMask |= identifierBit;
        }
        if (passSpecification.clearsEquilibrationFields != SimulationFieldMask::None &&
            passSpecification.kind != SimulationPassKind::Equilibration) {
            graph.errorMessage =
                "Only Equilibration passes may clear dirty fields: " + std::string(passSpecification.identifier);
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
        for (const std::string_view dependencyIdentifier : passSpecifications[index].afterPassIdentifiers) {
            if (dependencyIdentifier.empty()) {
                continue;
            }
            const int dependencyIndex = findIndex(dependencyIdentifier);
            if (dependencyIndex < 0) {
                graph.errorMessage =
                    "Unknown dependency '" + std::string(dependencyIdentifier) + "' in pass '" +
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
    graph.activeDispatchFlags.resize(passCount, 0U);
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

    // 3. Determine which fused GPU execution groups contain at least one enabled non-Equilibration pass.
    std::array<bool, 256> groupHasEnabledWork{};
    for (std::size_t index = 0U; index < passCount; ++index) {
        if (graph.enabledFlags[index] == 0U) {
            continue;
        }
        const SimulationPassSpecification& passSpecification = graph.orderedPasses[index];
        if (passSpecification.kind != SimulationPassKind::Equilibration &&
            passSpecification.fusedExecutionGroupIdentifier != 0U) {
            groupHasEnabledWork[passSpecification.fusedExecutionGroupIdentifier] = true;
        }
    }

    // 4. Verify equilibration dirty-field invariant across the ordered execution trace:
    //    any non-Equilibration pass that writes or dirties TotalEnthalpy (or AnchorInteriorEnthalpy)
    //    must be followed by an enabled Equilibration pass clearing that bit before downstream passes read
    //    derived phase/temperature, before transitioning to another GPU execution group, and before the step concludes.
    SimulationFieldMask dirtyEquilibration = SimulationFieldMask::None;
    std::uint8_t activeExecutionGroup = 0U;
    for (std::size_t index = 0U; index < passCount; ++index) {
        if (graph.enabledFlags[index] == 0U) {
            continue;
        }
        const SimulationPassSpecification& passSpecification = graph.orderedPasses[index];
        const std::uint64_t identifierBit = simulationPassIdentifierBit(passSpecification.passIdentifier);
        graph.enabledPassIdentifierMask |= identifierBit;

        const std::uint8_t passGroup = passSpecification.fusedExecutionGroupIdentifier;
        if (passSpecification.kind == SimulationPassKind::Equilibration &&
            passGroup != 0U &&
            !groupHasEnabledWork[passGroup]) {
            continue;
        }

        if (activeExecutionGroup != 0U &&
            passGroup != 0U &&
            passGroup != activeExecutionGroup &&
            dirtyEquilibration != SimulationFieldMask::None) {
            graph.errorMessage =
                "Pass '" + std::string(passSpecification.identifier) +
                "' enters a new GPU execution group while previous group left equilibration dirty.";
            return graph;
        }

        const bool readsDerivedThermodynamics =
            hasSimulationField(passSpecification.reads, SimulationFieldMask::Temperature) ||
            hasSimulationField(passSpecification.reads, SimulationFieldMask::SolidFraction) ||
            hasSimulationField(passSpecification.reads, SimulationFieldMask::MaterialPhase);
        if (passSpecification.kind != SimulationPassKind::Equilibration &&
            readsDerivedThermodynamics &&
            hasSimulationField(dirtyEquilibration, SimulationFieldMask::TotalEnthalpy)) {
            graph.errorMessage =
                "Pass '" + std::string(passSpecification.identifier) +
                "' reads derived Temperature/SolidFraction/MaterialPhase while TotalEnthalpy equilibration is dirty.";
            return graph;
        }

        SimulationFieldMask effectiveDirtyFields = passSpecification.dirtiesEquilibrationFields;
        if (passSpecification.kind != SimulationPassKind::Equilibration) {
            if (hasSimulationField(passSpecification.writes, SimulationFieldMask::TotalEnthalpy)) {
                effectiveDirtyFields = effectiveDirtyFields | SimulationFieldMask::TotalEnthalpy;
            }
            if (hasSimulationField(passSpecification.writes, SimulationFieldMask::AnchorInteriorEnthalpy)) {
                effectiveDirtyFields = effectiveDirtyFields | SimulationFieldMask::AnchorInteriorEnthalpy;
            }
        }

        const bool passIsActiveForDispatch =
            (passSpecification.kind != SimulationPassKind::Equilibration) ||
            ((dirtyEquilibration & passSpecification.clearsEquilibrationFields) != SimulationFieldMask::None);
        if (passIsActiveForDispatch) {
            graph.activeDispatchFlags[index] = 1U;
            graph.activeDispatchPassIdentifierMask |= identifierBit;
        }

        dirtyEquilibration = dirtyEquilibration | effectiveDirtyFields;
        dirtyEquilibration = dirtyEquilibration & (~passSpecification.clearsEquilibrationFields);
        if (passGroup != 0U) {
            activeExecutionGroup = passGroup;
        }
    }

    if (dirtyEquilibration != SimulationFieldMask::None) {
        graph.errorMessage =
            "Simulation pass DAG terminates with unequilibrated dirty fields (missing mandatory Equilibration pass).";
        return graph;
    }

    graph.isValid = true;
    return graph;
}

} // namespace derivean::simulation::pipeline
