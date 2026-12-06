#pragma once

#include "globe/type/GlobeRaycastHit.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::globe {

GlobeRaycastHit raycastOrbitalGlobe(
    const glm::vec3& rayOrigin,
    const glm::vec3& rayDirectionUnit,
    float globeRadius
) noexcept;

} // namespace derivean::engine::globe
