#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::simulation::transfer {
struct TransferAmount {
    std::vector<world::ComponentMass> components{};
    double internalEnergyJoules = 0;
    core::Vector3Double momentumKilogramMetersPerSecond{};
    bool operator==(const TransferAmount&) const = default;
};
} // namespace derivean::simulation::transfer
