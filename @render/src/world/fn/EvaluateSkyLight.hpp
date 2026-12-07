#pragma once

#include "world/type/SkyLightingState.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Applies Bennett (1982) horizon atmospheric refraction to a unit ENU sun direction scaled by the
// observer's authoritative atmospheric column optical depth (zero in vacuum or above the atmosphere).
[[nodiscard]] glm::vec3 applyBennettAtmosphericRefractionToDirection(
    const glm::vec3& trueSunDirectionEnu,
    double atmosphericColumnScale
) noexcept;

// Evaluates pressure-gated physical Kasten-Young (1989) + Bruneton & Neyret (2008) atmospheric solar
// transmittance, Bennett (1982) horizon refraction, 3-lobe directional hemisphere sky fill (zenith /
// sunward / anti-solar), sunlit ground bounce, and calibrated AgX exposure for local ENU surface
// shading (+X = East, +Y = Up, +Z = -North). At 0 Pa vacuum, optical depth, refraction, scattering,
// and atmospheric night fill vanish continuously while direct solar transmittance equals 1.0.
// All solar-driven direct and scattered terms scale strictly by solarIrradianceScale (0.0 at 0 W/m^2).
[[nodiscard]] SkyLightingState evaluateSkyLighting(
    const glm::vec3& sunDirectionEnu,
    double surfaceAtmosphericPressurePascals,
    double solarIrradianceScale = 1.0
) noexcept;

} // namespace derivean::render::world
