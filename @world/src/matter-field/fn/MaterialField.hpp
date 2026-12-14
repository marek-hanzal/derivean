#pragma once
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
[[nodiscard]] bool hasMaterialFieldGradients(const MaterialFields& fields);
[[nodiscard]] std::span<const MaterialFieldGradient> pointFieldGradients(const MaterialFields& fields,
                                                                         std::uint32_t point);
[[nodiscard]] Vector3Double fieldGradient(std::span<const MaterialFieldGradient> gradients,
                                          MaterialFieldQuantity quantity, std::uint32_t component = 0);

// Evaluate a known owner's trace, including its closed boundary. The caller establishes ownership
// of the position. A zero-density trace carries no velocity.
[[nodiscard]] std::expected<MaterialFieldSample, std::string> sampleMaterialField(const MaterialFields& fields,
                                                                                  std::uint32_t point,
                                                                                  Vector3Double positionMeters);
} // namespace derivean::world
