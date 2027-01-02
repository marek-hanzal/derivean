#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Grazing double-limb atmospheric refraction spectra illuminating the Moon inside a planet's geometric umbra
// (Danjon 1921; Garcia Munoz & Palle 2011; docs/credits.md). Strictly zero in vacuum.
struct alignas(16) PlanetaryUmbralRefraction {
    // rgb: outer-umbra grazing refracted solar irradiance (copper-orange on 1-bar Earth),
    // w: maximum double-limb atmospheric horizontal refraction deflection angle in SI radians (~68 arcmin at 1 bar
    // Earth; 0.0 in vacuum), compared directly against actual lunar umbral angular depth in the shader.
    glm::vec4 outerIrradianceAndMaximumDeflectionRadians{0.0f, 0.0f, 0.0f, 0.0f};
    // rgb: deep-umbra core refracted solar irradiance (dark crimson on 1-bar Earth),
    // w: stratospheric Chappuis ozone turquoise umbral-rim fringe strength in [0, 1] (0 on anoxic/airless worlds).
    glm::vec4 coreIrradianceAndOzoneFringe{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(PlanetaryUmbralRefraction) == 32U);

} // namespace derivean::render::world
