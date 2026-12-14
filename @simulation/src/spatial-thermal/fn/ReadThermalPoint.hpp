#pragma once
#include "matter-query/schema/PointReading.hpp"
#include "spatial-thermal/schema/LocalThermalState.hpp"
#include "spatial-thermal/schema/MaterialStates.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include <expected>
#include <optional>
#include <span>
#include <string>

namespace derivean::simulation::spatialThermal {
// Use the S09d point or one-sided trace. Its sample supplies local composition,
// material density and energy density. The returned thermal state is absent in vacuum.
[[nodiscard]] std::expected<std::optional<LocalThermalState>, std::string> readThermalPoint(
    const world::PointReading& point, const MaterialStates& material,
    std::span<const thermodynamics::ComponentLaw> laws);
} // namespace derivean::simulation::spatialThermal
