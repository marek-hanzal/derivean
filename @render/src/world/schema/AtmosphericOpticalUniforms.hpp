#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches AtmosphericOpticalUniforms in SkyAtmosphericShell.slang byte-for-byte.
// Carries composition-driven Rayleigh/Mie/absorption optical depths and multiple-scattering parameters computed from
// authoritative PlanetColumns::atmosphere (Sneep & Ubachs 2005; Bruneton & Neyret 2008; Hillaire 2020).
struct alignas(16) AtmosphericOpticalUniforms {
    // xyz: vertical Rayleigh optical depth RGB (pressure & composition scaled), w: Mie phase asymmetry g.
    glm::vec4 rayleighOpticalDepthAndMieAsymmetry{0.0f, 0.0f, 0.0f, 0.74f};
    // xyz: vertical Mie optical depth RGB (aerosol / steam / CO2 / silicate haze), w: multi-scattering weight [0, 1].
    glm::vec4 mieOpticalDepthAndMultiScatterWeight{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: vertical absorption / ozone optical depth RGB (zero on abiotic anoxic worlds), w: diffuse sky-dome boost.
    glm::vec4 absorptionOpticalDepthAndSkyIrradianceBoost{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz: linear multiple-scattering sky/haze tint RGB, w: surface direct-sun atmospheric transmittance [0, 1].
    glm::vec4 multiScatterTintAndSurfaceSunTransmittance{1.0f, 1.0f, 1.0f, 1.0f};
};

static_assert(sizeof(AtmosphericOpticalUniforms) == 64U);

} // namespace derivean::render::world
