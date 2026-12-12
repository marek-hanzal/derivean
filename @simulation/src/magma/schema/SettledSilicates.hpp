#pragma once
#include "interior/schema/MantleProfile.hpp"
#include "magma/schema/SilicateDeposit.hpp"
#include <cstdint>
#include <vector>

namespace derivean::simulation::magma {
struct SettledSilicates {
    interior::MantleProfile profile;
    std::uint32_t panelWidth{};
    std::vector<SilicateDeposit> deposits;
};
} // namespace derivean::simulation::magma
