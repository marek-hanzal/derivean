#pragma once

#include "chemistry/schema/ElementMasses.hpp"

#include <cstdint>

namespace derivean::simulation::chemistry {

[[nodiscard]] ElementMasses initialLiquidCore(double massKilograms) noexcept;
[[nodiscard]] ElementMasses initialPrimitiveMantle(double massKilograms, std::uint64_t seed) noexcept;

} // namespace derivean::simulation::chemistry
