#pragma once
#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {
struct VolatilePartition {
    GasAmounts gasMoles{};
    GasAmounts dissolvedMoles{};
    double vaporKilograms{};
    double pressurePascals{};
    double carbonDioxideBars{};
};
} // namespace derivean::simulation::atmosphere
