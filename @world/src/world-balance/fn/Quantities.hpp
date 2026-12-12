#pragma once

#include "world-balance/constant/Resolution.hpp"
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <optional>

namespace derivean::world {

[[nodiscard]] std::optional<MaterialBalance> makeBalance(double massKilograms, double enthalpyJoules,
                                                         Vector3Double momentumKilogramMetersPerSecond = {}) noexcept;
[[nodiscard]] double massKilograms(const MaterialBalance& balance) noexcept;
[[nodiscard]] double enthalpyJoules(const MaterialBalance& balance) noexcept;
[[nodiscard]] Vector3Double momentumKilogramMetersPerSecond(const MaterialBalance& balance) noexcept;

} // namespace derivean::world
