#pragma once

#include "material/schema/LinearRgbColor.hpp"
#include <expected>
#include <string_view>

namespace derivean::simulation::material {

// CIE 1931 observer-weighted radiance in W/(m² sr), in the linear sRGB basis.
// Negative channels are meaningful before addition of reflected light.
[[nodiscard]] std::expected<LinearRgbColor, std::string_view> blackbodyRadiance(double temperatureKelvin) noexcept;

// Standalone nonnegative display color. Retains the legacy black fallback for invalid input.
// Use checked, signed blackbodyRadiance for all surface lighting.
[[nodiscard]] LinearRgbColor computeBlackbodyLinearRgb(double temperatureKelvin) noexcept;

} // namespace derivean::simulation::material
