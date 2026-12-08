#pragma once

#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "pipeline/type/SimulationPassSpecification.hpp"

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace derivean::simulation::pipeline {

struct CompiledSimulationGraph {
    bool isValid = false;
    std::string errorMessage;
    std::vector<SimulationPassSpecification> orderedPasses;
    std::vector<std::uint8_t> enabledFlags;
    // Active dispatch flags match enabledFlags for Process/Boundary passes and are set for Equilibration
    // passes strictly when an upstream enabled pass dirtied at least one field they equilibrate.
    std::vector<std::uint8_t> activeDispatchFlags;
    std::uint64_t enabledPassIdentifierMask = 0ULL;
    std::uint64_t activeDispatchPassIdentifierMask = 0ULL;

    static_assert(
        sizeof(enabledPassIdentifierMask) * 8U == kMaximumCompiledSimulationGraphPassBitCount &&
            sizeof(activeDispatchPassIdentifierMask) * 8U == kMaximumCompiledSimulationGraphPassBitCount,
        "CompiledSimulationGraph pass bitmasks must match kMaximumCompiledSimulationGraphPassBitCount (64)"
    );

    [[nodiscard]] int findPassIndex(std::string_view identifier) const noexcept {
        for (std::size_t index = 0U; index < orderedPasses.size(); ++index) {
            if (orderedPasses[index].identifier == identifier) {
                return static_cast<int>(index);
            }
        }
        return -1;
    }

    [[nodiscard]] bool isPassEnabled(std::string_view identifier) const noexcept {
        const int index = findPassIndex(identifier);
        return isValid && index >= 0 && enabledFlags[static_cast<std::size_t>(index)] != 0U;
    }

    [[nodiscard]] bool isPassIdentifierEnabled(SimulationPassIdentifier passIdentifier) const noexcept {
        const std::uint64_t bitMask = simulationPassIdentifierBit(passIdentifier);
        return isValid && bitMask != 0ULL && ((enabledPassIdentifierMask & bitMask) != 0ULL);
    }

    [[nodiscard]] bool isPassIdentifierActiveForDispatch(SimulationPassIdentifier passIdentifier) const noexcept {
        const std::uint64_t bitMask = simulationPassIdentifierBit(passIdentifier);
        return isValid && bitMask != 0ULL && ((activeDispatchPassIdentifierMask & bitMask) != 0ULL);
    }
};

} // namespace derivean::simulation::pipeline
