#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::chemistry {

[[nodiscard]] ElementMasses initialLiquidCore(double massKilograms) noexcept;
[[nodiscard]] ElementMasses initialPrimitiveMantle(double massKilograms, double hydrogenDraw, double carbonDraw,
                                                   double nitrogenDraw) noexcept;

} // namespace derivean::simulation::chemistry
