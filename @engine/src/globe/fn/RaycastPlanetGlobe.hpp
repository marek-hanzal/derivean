#pragma once

#include "globe/type/GlobeRaycastHit.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::globe {

GlobeRaycastHit raycastOrbitalGlobe(
    const glm::vec3& rayOrigin,
    const glm::vec3& rayDirectionUnit,
    float globeRadius
) noexcept;

// Computes NDC (scaleX, scaleY) for the 2:1 equirectangular flat map projection matching original DeRivean.
[[nodiscard]] glm::vec2 computeOrbitalFlatMapScale(
    float viewportAspectRatio,
    float flatZoom
) noexcept;

// Raycasts normalized screen coordinates [0..1] onto the 2:1 equirectangular flat planet map.
[[nodiscard]] GlobeRaycastHit raycastOrbitalFlatMap(
    float normalizedScreenX,
    float normalizedScreenY,
    float viewportAspectRatio,
    float flatCenterLonRadians,
    float flatCenterLatRadians,
    float flatZoom
) noexcept;

} // namespace derivean::engine::globe
