#pragma once
#include "chemistry/schema/ElementMasses.hpp"
#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/SilicateDeposit.hpp"
#include <cstdint>
#include <vector>

namespace derivean::simulation::magma {
struct SettledSilicates {
    interior::MantleProfile profile;
    std::uint32_t panelWidth{};
    std::vector<SilicateDeposit> deposits;
    chemistry::ElementMasses inheritedElements{};
    std::vector<chemistry::ElementMasses> surfaceElements;
};
} // namespace derivean::simulation::magma
