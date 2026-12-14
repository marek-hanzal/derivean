#pragma once
#include "spatial-thermal/schema/MaterialStates.hpp"
#include <cstdint>
#include <expected>
#include <string>

namespace derivean::simulation::spatialThermal {
[[nodiscard]] bool hasThermalGradient(const world::MaterialFields& fields, std::uint32_t point);
[[nodiscard]] std::expected<void, std::string> validateMaterialSource(const world::MaterialFields* fields,
                                                                      const MaterialStates& material);
[[nodiscard]] std::expected<void, std::string> validateThermalState(const world::MaterialFields& fields,
                                                                    std::uint32_t point,
                                                                    const thermodynamics::ThermodynamicState& state);
} // namespace derivean::simulation::spatialThermal
