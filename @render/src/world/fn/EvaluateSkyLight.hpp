#pragma once

#include "world/type/SkyLightingState.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Evaluates pressure-gated physical Kasten-Young (1989) + Bruneton & Neyret (2008) atmospheric solar
// transmittance, Bennett (1982) horizon refraction, 3-lobe directional hemisphere sky fill (zenith /
// sunward / anti-solar), sunlit ground bounce, and calibrated AgX exposure for local ENU surface
// shading (+X = East, +Y = Up, +Z = -North). At 0 Pa vacuum, optical depth, refraction, scattering,
// and atmospheric night fill vanish continuously while direct solar transmittance equals 1.0.
[[nodiscard]] SkyLightingState evaluateSkyLighting(
    const glm::vec3& sunDirectionEnu,
    double surfaceAtmosphericPressurePascals
) noexcept;

} // namespace derivean::render::world
