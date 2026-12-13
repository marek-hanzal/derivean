#pragma once

#include "plate-survey/schema/PlateSurvey.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world {

inline constexpr glm::vec3 unconnectedColor{0.20f, 0.22f, 0.26f};
inline constexpr std::array plateBoundaryColors{glm::vec3{}, glm::vec3{0.22f, 1.f, 1.f}, glm::vec3{1.f, 0.37f, 0.35f},
                                                glm::vec3{1.f, 0.83f, 0.20f}};
inline constexpr std::array plateBoundaryLabels{"", "Opening", "Closing", "Sliding"};

// A grid seam or a velocity difference in the melt alone is not a plate boundary.
// The dominant component identifies the stroke. Both signed values remain in the probe.
[[nodiscard]] inline unsigned plateBoundary(const simulation::planet::PlateSurvey& survey,
                                            const simulation::planet::PlateInterface& contact) noexcept {
    const auto first = survey.columns[contact.edge.first].region;
    const auto second = survey.columns[contact.edge.second].region;
    if (!first || !second || first == second) {
        return 0;
    }
    const double separation = contact.motion.separationMetersPerSecond;
    if (std::abs(contact.motion.slidingMetersPerSecond) > std::abs(separation)) {
        return 3;
    }
    return separation > 0. ? 1 : separation < 0. ? 2 : 0;
}

[[nodiscard]] inline auto plateSurface(const simulation::planet::PlateSurvey& survey) noexcept {
    return std::span(survey.layers).last(survey.columns.size());
}

[[nodiscard]] inline double maximumPlateSpeed(const simulation::planet::PlateSurvey& survey) noexcept {
    double maximum = 0.;
    for (const auto& layer : plateSurface(survey)) {
        maximum = std::max(maximum, computeVectorLength(layer.tangentVelocityMetersPerSecond));
    }
    return maximum;
}

} // namespace derivean::render::world
