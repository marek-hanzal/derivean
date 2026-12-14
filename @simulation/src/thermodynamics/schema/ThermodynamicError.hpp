#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::simulation::thermodynamics {
enum class ThermodynamicFailure { invalidInput, unknownComponent, unsupportedState, ambiguousState, numericalFailure };

struct ThermodynamicError {
    ThermodynamicFailure failure;
    std::string reason;
    std::vector<std::uint32_t> components{};
};
} // namespace derivean::simulation::thermodynamics
