#pragma once

#include "world/type/SkyLightingState.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Evaluates physical Kasten-Young (1989) atmospheric solar transmittance, 3-lobe directional
// hemisphere sky fill (zenith / sunward / anti-solar), sunlit ground bounce, and calibrated AgX
// exposure for local ENU surface shading (+X = East, +Y = Up, +Z = -North).
[[nodiscard]] SkyLightingState evaluateSkyLighting(const glm::vec3& sunDirectionEnu) noexcept;

} // namespace derivean::render::world
