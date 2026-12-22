#pragma once

#include <algorithm>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Blends basalt and felsic EOS matte diffuse albedos and applies metallic-iron charcoal darkening identically across
// crustal relief extraction, column property reads, and local surface-flow initialization.
[[nodiscard]] inline glm::vec3 computeCrustalMatteSurfaceAlbedoRgb(const glm::vec3& basaltAlbedoRgb,
                                                                   const glm::vec3& felsicAlbedoRgb,
                                                                   double felsicSilicateFraction,
                                                                   double ironMassFraction) noexcept {
    constexpr glm::vec3 ironRichRockAlbedo{0.072f, 0.076f, 0.086f};
    const float felsicWeight = static_cast<float>(std::clamp(felsicSilicateFraction, 0.0, 1.0));
    const glm::vec3 silicateAlbedo = glm::mix(basaltAlbedoRgb, felsicAlbedoRgb, felsicWeight);
    const float ironWeight = static_cast<float>(std::clamp(ironMassFraction * 3.5, 0.0, 1.0));
    return glm::mix(silicateAlbedo, ironRichRockAlbedo, ironWeight);
}

// Physically inspired strictly matte geological diffuse albedo in linear sRGB (zero specular reflection).
// Shared between the orbital globe map and the 3D voxel surface renderer so both views show identical matter.
[[nodiscard]] inline glm::vec3 computeMatteSurfaceAlbedoRgb(double ironFraction, double liquidFraction,
                                                            double temperatureKelvin) noexcept {
    // Basaltic/olivine mafic silicate rock vs darker iron-bearing metallic-charcoal crust.
    const glm::vec3 silicateRockAlbedo{0.165f, 0.142f, 0.118f};
    const glm::vec3 ironRichRockAlbedo{0.072f, 0.076f, 0.086f};
    const glm::vec3 moltenBasaltAlbedo{0.052f, 0.042f, 0.038f};

    const float ironWeight = static_cast<float>(std::clamp(ironFraction * 3.5, 0.0, 1.0));
    const glm::vec3 solidAlbedo = glm::mix(silicateRockAlbedo, ironRichRockAlbedo, ironWeight);

    // Hotter cooling crust darkens slightly toward fresh dark basaltic scoria before melting.
    const float crustDarkening = static_cast<float>(std::clamp((temperatureKelvin - 850.0) / 700.0, 0.0, 1.0));
    const glm::vec3 cooledToHotRock = glm::mix(solidAlbedo, solidAlbedo * 0.62f, crustDarkening);

    const float meltWeight = static_cast<float>(std::clamp(liquidFraction, 0.0, 1.0));
    return glm::mix(cooledToHotRock, moltenBasaltAlbedo, meltWeight);
}

} // namespace derivean::engine::surfaceExplorer
