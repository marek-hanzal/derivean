#pragma once
#include "surface-contact/schema/VolatilePartition.hpp"
#include <optional>

namespace derivean::simulation::atmosphere {
// All amounts are for a square metre. The oxygen in dry oxides is excluded.
[[nodiscard]] std::optional<VolatilePartition> equilibrateVolatiles(
    const chemistry::ElementMasses& mobile, double dryKilograms, double gravity, double temperatureKelvin,
    const GasAmounts& gibbsOverGasConstantTemperature) noexcept;
} // namespace derivean::simulation::atmosphere
