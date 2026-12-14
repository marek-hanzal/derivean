#pragma once
#include "forsterite/fn/Isobars.hpp"
#include <optional>

namespace derivean::simulation::forsterite {
[[nodiscard]] double periclaseLiquidus(double pressurePascals);
[[nodiscard]] std::optional<MolarState> melt(const Isobar& liquid, double pressurePascals, double temperatureKelvin);
[[nodiscard]] std::size_t solidIndex(const SolidEnvelope& solids, double temperatureKelvin);
[[nodiscard]] MolarState solid(const SolidEnvelope& solids, std::size_t index, double temperatureKelvin);
[[nodiscard]] std::optional<double> solidusIntersectionPascals();
[[nodiscard]] std::optional<double> solidus(const SolidEnvelope& solids, const Isobar& liquid, double pressurePascals);
} // namespace derivean::simulation::forsterite
