#pragma once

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
        return index >= 0 && enabledFlags[static_cast<std::size_t>(index)] != 0U;
    }
};

} // namespace derivean::simulation::pipeline
