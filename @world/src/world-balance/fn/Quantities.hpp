#pragma once

#include "world-balance/constant/Resolution.hpp"
#include "world-balance/schema/AngularMomentum.hpp"
#include "world-vector/schema/Vector3Double.hpp"

#include <optional>

namespace derivean::world {

[[nodiscard]] std::optional<MaterialBalance> makeBalance(double massKilograms, double internalEnergyJoules,
                                                         Vector3Double momentumKilogramMetersPerSecond = {}) noexcept;
// Signed transfers. A sub-quantum contribution can round to zero.
[[nodiscard]] bool quantizeMass(double kilograms, QuantityCount& counts) noexcept;
[[nodiscard]] bool quantizeHeat(double joules, QuantityCount& counts) noexcept;
// Project a signed whole-unit aggregate without a native 128-bit floating conversion.
[[nodiscard]] double wholeUnits(QuantityCount units) noexcept;
[[nodiscard]] double massKilograms(const MaterialBalance& balance) noexcept;
[[nodiscard]] double internalEnergyJoules(const MaterialBalance& balance) noexcept;
// Round the exact signed ratio once to binary64, ties to even. Nonpositive mass returns a quiet NaN.
[[nodiscard]] double specificEnergyJoulesPerKilogram(QuantityCount energyCounts, QuantityCount massCounts) noexcept;
[[nodiscard]] Vector3Double momentumKilogramMetersPerSecond(const MaterialBalance& balance) noexcept;

[[nodiscard]] std::optional<AngularMomentum> makeAngularMomentum(Vector3Double kilogramSquareMetersPerSecond) noexcept;
[[nodiscard]] Vector3Double angularMomentumKilogramSquareMetersPerSecond(const AngularMomentum& momentum) noexcept;

} // namespace derivean::world
