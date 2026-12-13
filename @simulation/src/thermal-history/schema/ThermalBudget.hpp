#pragma once

#include "thermal-history/schema/ThermalAmount.hpp"

namespace derivean::simulation::planet {

struct ThermalBudget {
    ThermalAmount absorbed{};
    ThermalAmount emitted{};
    ThermalAmount radiogenic{};
    bool operator==(const ThermalBudget&) const = default;
};

} // namespace derivean::simulation::planet
