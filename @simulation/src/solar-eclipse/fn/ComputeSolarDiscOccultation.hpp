#pragma once

#include "solar-eclipse/schema/SolarDiscOccultation.hpp"

namespace derivean::simulation::astronomy {

// Positions use one frame and one instantaneous snapshot. Both bodies are opaque spheres.
[[nodiscard]] SolarDiscOccultation computeSolarDiscOccultation(const math::Vector3Double& observerToSunMeters,
                                                               const math::Vector3Double& observerToOcculterMeters,
                                                               double occulterRadiusMeters) noexcept;

} // namespace derivean::simulation::astronomy
