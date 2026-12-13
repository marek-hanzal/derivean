#pragma once
#include <cstdint>

namespace derivean::world {
struct ComponentMass {
    std::uint32_t component;
    double kilograms;
    bool operator==(const ComponentMass&) const = default;
};
} // namespace derivean::world
